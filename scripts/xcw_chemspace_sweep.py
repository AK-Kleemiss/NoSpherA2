#!/usr/bin/env python3
"""Chemical-space sweep of XCW fitting on synthetic data with a known truth: generate, run, check, tabulate.

    python scripts/xcw_chemspace_sweep.py generate --out xsweep [--set full|default] [--seed 20261128]
    python scripts/xcw_chemspace_sweep.py run --dir xsweep --exe build/release-linux/bin/NoSpherA2 [--cpus 4] [--jobs 1]
    python scripts/xcw_chemspace_sweep.py pyscf --dir xsweep                       # oracle 3, lambda 0 against PySCF
    python scripts/xcw_chemspace_sweep.py tables --dir xsweep                      # xcw_failures.tsv, xcw_timing.tsv
    python scripts/xcw_chemspace_sweep.py subset --dir xsweep --to tests/xcw_chemspace/cases

The structures, cells and data are made with the helpers of tests/xcw_matrix/make_fixture.py (parse_ops,
cell_matrix, write_model_cif, unique_hkl, truth_amplitudes, observe). tests/xcw_chemspace/README.md has the strata,
the oracles and their tolerances.
"""
import argparse, importlib.util, json, math, os, pathlib, re, shutil, subprocess, sys, time
import numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))
import chemspace_sweep as cs  # noqa: E402

_spec = importlib.util.spec_from_file_location("make_fixture", REPO / "tests" / "xcw_matrix" / "make_fixture.py")
mf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mf)

BOHR = 0.529177210903
SG = {"P1": ["x,y,z"],
      "P-1": ["x,y,z", "-x,-y,-z"],
      "P21/c": ["x,y,z", "-x,y+1/2,-z+1/2", "-x,-y,-z", "x,-y+1/2,z+1/2"],
      "P212121": ["x,y,z", "-x+1/2,-y,z+1/2", "x+1/2,-y+1/2,-z", "-x,y+1/2,-z+1/2"],
      "P213": ["x,y,z", "-x+1/2,-y,z+1/2", "x+1/2,-y+1/2,-z", "-x,y+1/2,-z+1/2", "z,x,y", "z+1/2,-x+1/2,-y",
               "-z+1/2,-x,y+1/2", "-z,x+1/2,-y+1/2", "y,z,x", "-y,z+1/2,-x+1/2", "y+1/2,-z+1/2,-x", "-y+1/2,-z,x+1/2"]}
SG_NAME = {"P1": "P 1", "P-1": "P -1", "P21/c": "P 1 21/c 1", "P212121": "P 21 21 21", "P213": "P 21 3"}
PARTS = ["", "-becke", "-tfvc", "-mbis", "-embis"]
NOISE = {"clean": (10.0, 0.1, 0.0, 0.5), "medium": (10.0, 1.0, 0.01, 2.0), "poor": (10.0, 4.0, 0.04, 10.0)}
TRUTH_OF = {"sto-3g": "def2-svp", "def2-svp": "def2-tzvp", "def2-tzvp": "def2-tzvpp", "x2c-svpall": "x2c-tzvpall", "jorge-dzp": "jorge-tzp"}
FIT_NBF, TRUTH_NBF, MAX_REFL, WALL_CAP = 400, 900, 40000, 1500.0


def u_of(e):
    return 0.03 if e == "H" else 0.018


def nbf_xcw(els, basis):
    """Basis functions for the budget. x2c sets are not in occ's JSON: estimated as def2's count, doubled above Kr
    where def2 leaves the core to an ECP (the library CSVs store general contractions in more than one way)."""
    if basis.startswith("x2c") or basis.startswith("jorge"):
        ref = "def2-svp" if ("svp" in basis or "dzp" in basis) else "def2-tzvp"
        n = [cs.nbf_of([e], ref) for e in els]
        return None if None in n else sum(v * (2 if cs.Z[e] > 36 else 1) for v, e in zip(n, els))
    return cs.nbf_of(els, basis)


# ---------------------------------------------------------------- crystals
def clash_free(frac_sets, M, els, contact):
    """frac_sets: every symmetry image (list of arrays) of the asymmetric unit; the first is the asymmetric unit."""
    base = frac_sets[0] @ M.T
    for k, img in enumerate(frac_sets):
        for sh in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).T.reshape(-1, 3):
            if k == 0 and not sh.any():
                continue
            P = (img + sh) @ M.T
            d = np.linalg.norm(base[:, None, :] - P[None, :, :], axis=2)
            for i in range(len(els)):
                for j in range(len(els)):
                    lim = contact[0] if "H" in (els[i], els[j]) else contact[1]
                    if d[i, j] < lim:
                        return False
    return True


def pack(els, X, sg, angles=(90.0, 90.0, 90.0), centre=(0.23, 0.31, 0.27), contact=(2.0, 2.9), special=False):
    """Smallest orthogonal-ish cell (grown on the shortest edge first) in which no image comes too close."""
    ops = mf.parse_ops([o.upper().replace("X", "X") for o in SG[sg]])
    X = X - X.mean(0)
    L = (X.max(0) - X.min(0)) + 2.6
    for _ in range(400):
        cell = (L[0], L[1], L[2]) + tuple(angles)
        M = mf.cell_matrix(*cell)
        frac = X @ np.linalg.inv(M).T + (np.zeros(3) if special else np.array(centre))
        imgs = [frac @ R.T + t for R, t in ops]
        if special:
            imgs = imgs[:1] + [i for i in imgs[1:] if not np.allclose(np.sort(i, 0), np.sort(frac, 0), atol=1e-6)]
        if clash_free(imgs, M, els, contact):
            return cell, frac
        L[np.argmin(L)] *= 1.04
    raise RuntimeError("no packing")


def centrosymmetrise(els, X):
    X = X - X.mean(0)
    used, keep = set(), []
    for i in range(len(els)):
        if i in used:
            continue
        d = np.linalg.norm(X + X[i], axis=1)
        j = int(np.argmin(d + 99 * (np.array(els) != els[i])))
        used |= {i, j}
        if i == j:
            keep.append((els[i], np.zeros(3)))
        else:
            p = 0.5 * (X[i] - X[j])
            keep.append((els[i], p))
    full_e, full_X, asym = [], [], []
    for e, p in keep:
        asym.append((e, p))
        full_e.append(e)
        full_X.append(p)
        if np.linalg.norm(p) > 1e-6:
            full_e.append(e)
            full_X.append(-p)
    return asym, full_e, np.array(full_X)


# ---------------------------------------------------------------- the case list
ORG = ["O", "N", "F", "C", "CO", "NC=O", "NC(N)=O", "OC=O", "CC(=O)O", "[NH3+]CC(=O)[O-]", "OCCO", "CC#N", "C1CC1",
       "FC(F)F", "C[N+](=O)[O-]", "OC1C(O)C(O)C(O)C(O)C1O", "CC(C)(C)O", "c1ccc(O)cc1", "CCCCCCCCCCCC", "OC(=O)CCC(=O)O"]
SPCL = ["CS", "CSC", "O=S=O", "P", "OP(=O)(O)O", "ClCCl", "ClC(Cl)(Cl)Cl", "c1ccsc1", "CC(=O)Cl", "CS(C)=O", "S1SSSSSSS1"]
CENTRO = ["C=C", "c1ccccc1", "O=C=O", "OC(=O)C(=O)O", "c1ccc2ccccc2c1", "ClC=CCl"]


def gen_cases(seed, full=True):
    rng = np.random.default_rng(seed)
    cases = []

    def add(stratum, name, els, X, q=0, m=None, sg=None, **kw):
        nel = sum(cs.Z[e] for e in els) - q
        if m is None:
            m = 1 if nel % 2 == 0 else 2
        c = dict(stratum=stratum, name=name, elements=list(els), coords=np.asarray(X, float).tolist(), charge=int(q),
                 mult=int(m), sg=sg or ["P1", "P-1", "P21/c", "P212121"][len(cases) % 4], fit_basis="sto-3g",
                 dmin=float(rng.choice([0.5, 0.6, 0.7, 0.8, 0.9])), noise=str(rng.choice(["clean", "medium", "medium", "poor"])),
                 ext=bool(rng.random() < 0.2), partition=PARTS[len(cases) % 5], ri=False, grown=False, mask=False,
                 halt=bool(rng.random() < 0.3), truth="hf", special=False, wrong=None, tags=[])
        c.update(kw)
        cases.append(c)
        return c

    for i, s in enumerate(ORG):
        els, X, q = cs.from_rdkit(s, seed + i)
        add("organic", "org_%02d" % i, els, X, q, fit_basis="def2-svp" if i % 5 == 4 and len(els) < 12 else "sto-3g")
    for i, s in enumerate(SPCL):
        els, X, q = cs.from_rdkit(s, seed + 50 + i)
        add("SPCl", "spcl_%02d" % i, els, X, q)
    for i, s in enumerate(CENTRO):
        els, X, q = cs.from_rdkit(s, seed + 80 + i)
        asym, fe, fX = centrosymmetrise(els, X)
        add("special", "centro_%02d" % i, fe, fX, 0, sg="P-1", special=True, grown=True, tags=["p1x"])
    tm = [("Zn", "tet", "Cl", 2.27, -2, 1), ("Cu", "lin", "Cl", 2.10, -1, 1), ("Zn", "tet", "NH3", 2.03, 2, 1),
          ("Cu", "lin", "NH3", 1.93, 1, 1), ("Fe", "tet", "Cl", 2.19, -1, 6), ("Co", "tet", "Cl", 2.27, -2, 4),
          ("Ni", "tet", "Cl", 2.25, -2, 3), ("Mn", "tet", "Cl", 2.37, -2, 6), ("Fe", "tet", "Cl", 2.30, -2, 5),
          ("Cu", "sqp", "Cl", 2.26, -2, 2)]
    for i, (M, g, L, d, q, m) in enumerate(tm):
        els, X = cs.complex_(M, g, L, d)
        add("3d", "tm_%02d_%s%s" % (i, M, L), els, X, q, m, uhf=m > 1)
    heavy = [("Ag", "lin", "Cl", 2.30, -1, 1, "def2-svp"), ("Ag", "lin", "NH3", 2.12, 1, 1, "sto-3g"), ("Pd", "sqp", "Cl", 2.31, -2, 1, "def2-svp"),
             ("Pt", "sqp", "Cl", 2.31, -2, 1, "def2-svp"), ("I", "lin", "I", 2.92, -1, 1, "sto-3g"), ("I", "lin", "Cl", 2.55, -1, 1, "def2-svp"),
             ("Hg", "lin", "Cl", 2.30, 0, 1, "def2-svp"), ("Pd", "sqp", "Cl", 2.31, -2, 1, "sto-3g")]
    for i, (M, g, L, d, q, m, b) in enumerate(heavy):
        els, X = cs.complex_(M, g, L, d)
        add("4d5d_heavy", "hv_%02d_%s%s_%s" % (i, M, L, b), els, X, q, m, fit_basis=b, tags=["ecp"] if b == "def2-svp" else [])
    for i, (M, g, L, d, q, m) in enumerate([("Ag", "lin", "Cl", 2.30, -1, 1), ("Pd", "sqp", "Cl", 2.31, -2, 1), ("Pt", "sqp", "Cl", 2.31, -2, 1),
                                           ("I", "lin", "I", 2.92, -1, 1), ("Hg", "lin", "Cl", 2.30, 0, 1)]):
        els, X = cs.complex_(M, g, L, d)
        add("4d5d_heavy", "ae_%02d_%s%s_x2c" % (i, M, L), els, X, q, m, fit_basis="x2c-svpall")
    els, X = (["I", "I"], np.array([[0, 0, 0], [2.67, 0, 0]]))
    add("4d5d_heavy", "I2_sto3g", els, X, fit_basis="sto-3g")
    # all-electron heavy atoms with segmented sets: the library's x2c-*all files keep one shell per l (BasisSetGenerator
    # flattened their general contractions), jorge-DZP/TZP are stored shell by shell
    for i, (M, g, L, d, q, m) in enumerate([("Ag", "lin", "Cl", 2.30, -1, 1), ("Pd", "sqp", "Cl", 2.31, -2, 1), ("Pt", "sqp", "Cl", 2.31, -2, 1),
                                           ("I", "lin", "I", 2.92, -1, 1), ("Hg", "lin", "Cl", 2.30, 0, 1)]):
        els, X = cs.complex_(M, g, L, d)
        add("4d5d_heavy", "jg_%02d_%s%s" % (i, M, L), els, X, q, m, fit_basis="jorge-dzp")
    for name, s, m in (("NO2", "N(=O)[O]", 2), ("O2", "O=O", 3), ("CH3", "[CH3]", 2), ("NO", "[N]=O", 2), ("allyl", "C=C[CH2]", 2),
                       ("CN", "[C]#N", 2)):
        els, X, q = cs.from_rdkit(s, seed + 120)
        add("open_shell", "rad_" + name, els, X, 0, m, uhf=True)
    for name, parts in (("NH4Cl", ["[NH4+]", "[Cl-]"]), ("NaNO3", ["[Na+]", "[O-][N+](=O)[O-]"]), ("guanidinium_formate", ["NC(N)=[NH2+]", "[O-]C=O"]),
                        ("ZnCl4_2NH4", ["[NH4+]", "Cl[Zn-2](Cl)(Cl)Cl", "[NH4+]"])):
        frags = []
        for s in parts:
            e, X, _ = cs.from_rdkit(s, seed)
            frags.append((e, X))
        els, X = cs.place_fragments(frags, gap=1.2)
        add("salts", "salt_" + name, els, X, 0, 1)
    for name, s in (("formate", "[O-]C=O"), ("NH4", "[NH4+]"), ("HSO4", "OS(=O)(=O)[O-]"), ("guanidinium", "NC(N)=[NH2+]")):
        els, X, q = cs.from_rdkit(s, seed + 140)
        add("ions", "ion_" + name, els, X, q)
    # Z' = 2: two molecules in the asymmetric unit
    for name, (s1, s2) in (("water_methanol", ("O", "CO")), ("2urea", ("NC(N)=O", "NC(N)=O")), ("acid_dimer", ("OC=O", "OC=O"))):
        e1, X1, _ = cs.from_rdkit(s1, seed + 160)
        e2, X2, _ = cs.from_rdkit(s2, seed + 161)
        els, X = cs.place_fragments([(e1, X1), (e2, X2)], gap=1.6)
        add("zprime2", "z2_" + name, els, X, 0, 1, sg="P1")
    # NH3 in P2_13 on the threefold axis: the cubic, special-position case, grown to the whole molecule
    a = 5.1305
    nh3 = [("N", (0.2103, 0.2103, 0.2103)), ("H", (0.3722, 0.2627, 0.1113)), ("H", (0.1113, 0.3722, 0.2627)), ("H", (0.2627, 0.1113, 0.3722))]
    add("special", "nh3_P213", [e for e, _ in nh3], np.array([f for _, f in nh3]) * a, sg="P213", special=True, grown=True,
        cell=(a, a, a, 90.0, 90.0, 90.0), frac=[f for _, f in nh3], asym_idx=[0, 1])
    # alanine in its own cell (tests/alanine_integrated_occ), the fixture XCW users know best
    add("organic", "alanine_P212121", [], [], sg="P212121", from_cif=str(REPO / "tests" / "alanine_integrated_occ" / "alanine.cif"))
    # grown and mask variants, RI partition subset, wrong charge / multiplicity
    base = [c for c in cases if c["stratum"] == "organic" and len(c["elements"]) <= 12 and not c.get("from_cif")]
    for c in base[:4]:
        add(c["stratum"], c["name"] + "_grown", c["elements"], c["coords"], c["charge"], c["mult"], sg="P212121", grown=True)
    for c in base[4:6]:
        add(c["stratum"], c["name"] + "_mask", c["elements"], c["coords"], c["charge"], c["mult"], sg="P1", mask=True)
    for c in [c for c in cases if c["stratum"] in ("organic", "SPCl", "3d")][::5][:8]:
        c["ri"] = True
    w = add("wrong_model", "wrong_charge_water", *cs.from_rdkit("O", seed)[:2], 0, 1, sg="P1", wrong=("charge", -2))
    w2 = add("wrong_model", "wrong_mult_O2", *cs.from_rdkit("O=O", seed)[:2], 0, 3, sg="P1", uhf=True, wrong=("mult", 1))
    # targets beyond a Hartree-Fock truth
    for s in ("O", "N", "F", "C=O"):
        els, X, q = cs.from_rdkit(s, seed + 200)
        for t in ("ccsd(t)", "ccsd", "mp2"):
            if t != "ccsd(t)" and s not in ("O", "C=O"):
                continue
            add("correlated", "cc_%s_%s" % (t.replace("(", "").replace(")", ""), s.replace("=", "")), els, X, sg="P212121",
                truth=t, fit_basis="sto-3g", truth_basis="cc-pvdz", noise="clean", ext=False, halt=False)
    for s in ("NC(N)=O", "[NH3+]CC(=O)[O-]"):
        els, X, q = cs.from_rdkit(s, seed + 220)
        for grown in (False, True):
            add("embedded", "pc_%s%s" % ("urea" if "N)=O" in s else "glycine", "_grown" if grown else ""), els, X, sg="P21/c",
                truth="pc", grown=grown, noise="medium", ext=False)
    for i, c in enumerate(cases):
        c["id"] = "%03d_%s" % (i, c["name"])
        c.setdefault("uhf", c["mult"] > 1)
        if c["fit_basis"] == "def2-tzvp" and len(c["elements"]) > 6:
            c["fit_basis"] = "def2-svp"
        heavy = any(cs.Z[e] > 36 for e in c["elements"])
        c.setdefault("truth_basis", "jorge-dzp" if heavy and c["fit_basis"] == "sto-3g" else TRUTH_OF[c["fit_basis"]])
    by = {}
    for c in cases:
        by.setdefault(c["stratum"], []).append(c)
    for st, cl in by.items():
        ok = [c for c in cl if not c["grown"] and not c["mask"] and c["truth"] == "hf" and not c["wrong"]]
        for k in rng.permutation(len(ok))[:3]:
            ok[k]["tags"].append("pyscf")
        for k in rng.permutation(len(ok))[:1]:
            ok[k]["tags"].append("det")
    if not full:
        pick = ["org_00", "org_04", "spcl_02", "tm_04_FeCl", "rad_O2", "salt_NH4Cl", "centro_00", "z2_water_methanol", "hv_00_AgCl_def2-svp"]
        cases = [c for c in cases if c["name"] in pick]
        for i, c in enumerate(cases):
            c.update(dmin=0.8, halt=False, noise="medium", ext=False, partition=PARTS[i % 5], ri=c["name"] == "org_04")
            if "ecp" not in c["tags"]:
                c.update(fit_basis="sto-3g", truth_basis="def2-svp")
    return cases


# ---------------------------------------------------------------- set-up of one case
def settings_line(c, basis, charge, mult, uhf, start=0.0, step=0.01, end=0.04, extra=""):
    s = "normal normal_conv params %d basis_set %s max_iter 100 F charge %d mult %d %s start %g step_size %g end %g" % (
        max(1, 9 * c.get("n_asym", 1)), basis, charge, mult, "uhf" if uhf else "rhf", start, step, end)
    if c["grown"]:
        s += " grown"
    if c["mask"]:
        s += " mask"
    return s + (" " + extra if extra else "") + "\n"


def read_cif_atoms(path):
    t = pathlib.Path(path).read_text()
    cell = [float(re.search(r"_cell_length_%s\s+([\d.]+)" % k, t).group(1)) for k in "abc"]
    cell += [float(re.search(r"_cell_angle_%s\s+([\d.]+)" % k, t).group(1)) for k in ("alpha", "beta", "gamma")]
    atoms = []
    for l in t.split("\n"):
        p = l.split()
        if len(p) >= 6 and re.match(r"^[A-Z][a-z]?\d", p[0]) and re.match(r"^[A-Z][a-z]?$", p[1]):
            try:
                atoms.append((p[0], p[1], tuple(float(v) for v in p[2:5])))
            except ValueError:
                pass
    return cell, atoms


def nearest_image_molecule(frac, cell, sg):
    """The symmetry image molecule (not the asymmetric unit itself) closest to it: the grown neighbour."""
    M = mf.cell_matrix(*cell)
    best = None
    for o, (R, t) in enumerate(mf.parse_ops([s.upper() for s in SG[sg]])):
        for sh in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).T.reshape(-1, 3):
            if o == 0 and not sh.any():
                continue
            img = frac @ R.T + t + sh
            d = np.linalg.norm((frac[:, None, :] - img[None, :, :]) @ M.T, axis=2).min()
            if best is None or d < best[0]:
                best = (d, img)
    return best[1]


def setup_case(c, d):
    d.mkdir(parents=True, exist_ok=True)
    if c.get("from_cif"):
        cell, atoms = read_cif_atoms(c["from_cif"])
        els = [a[1] for a in atoms]
        frac = np.array([a[2] for a in atoms])
        asym_e, asym_f = els, frac
    elif c["sg"] == "P213":
        cell = tuple(c["cell"])
        frac = np.array(c["frac"])
        els = c["elements"]
        asym_e, asym_f = [els[i] for i in c["asym_idx"]], frac[c["asym_idx"]]
    elif c["special"]:
        asym, full_e, full_X = centrosymmetrise(c["elements"], np.array(c["coords"]))
        cell, frac = pack(full_e, full_X, "P-1", angles=(90.0, 98.0, 90.0), special=True)
        frac = frac + 0.5
        els = full_e
        idx = [i for i in range(len(els)) if np.linalg.norm(frac[i] - 0.5) < 1e-8 or tuple(frac[i] - 0.5) > (0, 0, 0)]
        asym_e, asym_f = [els[i] for i in idx], frac[idx]
    else:
        els = c["elements"]
        ang = (90.0, 97.0, 90.0) if c["sg"] == "P21/c" else (90.0, 90.0, 90.0) if c["sg"] != "P1" else (88.0, 95.0, 91.0)
        cell, frac = pack(els, np.array(c["coords"]), c["sg"], angles=ang)
        asym_e, asym_f = els, frac
    cell = tuple(round(v, 6) for v in cell[:3]) + tuple(round(v, 4) for v in cell[3:])
    M = mf.cell_matrix(*cell)
    labels = ["%s%d" % (e, i + 1) for i, e in enumerate(asym_e)]
    atoms = [(l, e, tuple(f), u_of(e)) for l, e, f in zip(labels, asym_e, asym_f)]
    mf.write_model_cif(d / "model.cif", cell, SG_NAME[c["sg"]], SG[c["sg"]], atoms)
    if c["grown"]:
        if c["special"]:
            gf = frac
            ge = els
        else:
            img = nearest_image_molecule(np.array(asym_f), cell, c["sg"])
            gf = np.vstack([asym_f, img])
            ge = list(asym_e) * 2
        cs.write_xyz(d / "grown.xyz", ge, gf @ M.T)
    if "p1x" in c["tags"]:
        p1 = [("%s%d" % (e, i + 1), e, tuple(f), u_of(e)) for i, (e, f) in enumerate(zip(els, frac))]
        mf.write_model_cif(d / "model_p1.cif", cell, "P 1", ["x,y,z"], p1)
    molecule = list(ge) if c["grown"] else list(asym_e)
    nel = sum(cs.Z[e] for e in molecule) - c["charge"] * (2 if c["grown"] and not c["special"] else 1)
    refl = mf.unique_hkl(cell, SG[c["sg"]], 0.5 / c["dmin"])
    (d / "refl.json").write_text(json.dumps(refl))
    meta = dict(c, cell=list(cell), labels=labels, asym_elements=list(asym_e), n_asym=len(asym_e), molecule=molecule,
                nrefl=len(refl), fit_nbf=nbf_xcw(molecule, c["fit_basis"]), truth_nbf=nbf_xcw(molecule, c["truth_basis"]),
                nel_molecule=nel, size_class=cs.size_class(len(asym_e)))
    meta["coords"] = []
    (d / "case.json").write_text(json.dumps(meta, indent=1))
    return meta


def cmd_generate(a):
    out = pathlib.Path(a.out)
    for c in gen_cases(a.seed, a.set == "full"):
        try:
            setup_case(c, out / c["id"])
        except Exception as e:
            print("setup failed", c["id"], repr(e))
    print("cases in", out)


# ---------------------------------------------------------------- runs, parsing
def run(exe, args, cwd, timeout=WALL_CAP):
    env = dict(os.environ, OCC_DATA_PATH=str(REPO / "occ" / "share"), OMP_WAIT_POLICY="PASSIVE")
    t0 = time.perf_counter()
    try:
        p = subprocess.run([str(exe)] + args + ["-no_gpu", "-no_date"], cwd=cwd, capture_output=True, text=True,
                           timeout=timeout, env=env)
        rc, out = p.returncode, p.stdout + p.stderr
    except subprocess.TimeoutExpired as e:
        rc, out = "timeout", (e.stdout or b"").decode(errors="replace") if isinstance(e.stdout, bytes) else (e.stdout or "")
    wall = time.perf_counter() - t0
    log = pathlib.Path(cwd) / "NoSpherA2.log"
    scf = pathlib.Path(cwd) / "SCF.log"
    return dict(rc=rc, wall=wall, out=out, log=log.read_text(errors="replace") if log.exists() else "",
                scf=scf.read_text(errors="replace") if scf.exists() else "")


ERR = re.compile(r"(Error in |[Ee]xception|terminate called|what\(\)|Segmentation fault|Aborted|unable to converge)")


def first_error(r):
    L = (r["log"] + "\n" + r["out"]).split("\n")
    for i, l in enumerate(L):
        if ERR.search(l):
            return " | ".join(s.strip() for s in L[i:i + 3] if s.strip())[:300]
    return ""


def lambda_rows(log):
    rows = []
    for l in log.split("\n"):
        p = l.split()
        if len(p) >= 11 and re.match(r"^\d+\.\d{5}$", p[0]):
            try:
                v = [float(x) for x in p[:12]]
            except ValueError:
                v = None
            if v:
                rows.append(dict(lam=v[0], crit=v[1], goof=v[2], R1=v[3], E=v[4], pert=v[5], quant=v[6], crit_all=v[7],
                                 R1_all=v[8], wR2=v[9], wR2_all=v[10]))
            elif "nan" in l.lower() or "inf" in l.lower():
                rows.append(dict(lam=float(p[0]), nan=True))
    return rows


def scf_blocks(scf):
    """Iterations, Fock builds and Hessian products of every lambda solve in SCF.log."""
    out = []
    for m in re.finditer(r"Starting XCW SCF solver with lambda = ([\d.]+)(.*?)(?=Starting XCW SCF solver|\Z)", scf, re.S):
        body = m.group(2)
        conv = re.search(r"SCF converged in (\d+) iterations", body)
        fb = re.search(r"Fock builds: (\d+) \((\d+) iterations, (\d+) Hessian products, (\d+) rebuilds\)", body)
        out.append(dict(lam=float(m.group(1)), converged=bool(conv), iters=int(conv.group(1)) if conv else
                        len(re.findall(r"^ \d+\t", body, re.M)), fock=int(fb.group(1)) if fb else None,
                        hess=int(fb.group(3)) if fb else None, nan="nan" in body.lower()))
    return out


def gflops(log):
    st = {}
    i = log.rfind("Arithmetic throughput")
    for l in log[i:].split("\n")[3:] if i >= 0 else []:
        m = re.match(r"^(.{33}) (CPU|GPU)\s+(\d+)\s+([\d.]+)", l)
        if m:
            st[m.group(1).strip()] = (int(m.group(3)), float(m.group(4)) / 1000.0)
    return st


def read_fcalc(p):
    L = pathlib.Path(p).read_text().splitlines()
    scale = float(L[0].split("scale =")[1])
    F = {}
    for l in L[1:]:
        t = l.split()
        if len(t) >= 6:
            F[tuple(map(int, t[:3]))] = (float(t[3]), float(t[5]) / scale, float(t[6]) if len(t) > 6 else 0.0)
    return scale, F


def r_truth(F, Ft):
    """R of scale-free |F| against the truth, the relative scale fitted by least squares."""
    keys = [k for k in Ft if k in F]
    a = np.array([F[k][1] for k in keys])
    b = np.array([Ft[k] for k in keys])
    k = float(a @ b / (a @ a))
    return float(np.abs(k * a - b).sum() / b.sum())


def fcalc_files(d):
    return sorted(pathlib.Path(d).glob("NA2_*_Fcalc.txt"))


# ---------------------------------------------------------------- truths
def truth_hf(exe, d, meta, cpus):
    refl = [tuple(h) for h in json.loads((d / "refl.json").read_text())]
    t = d / "truth"
    t.mkdir(exist_ok=True)
    shutil.copy(d / "model.cif", t / "model.cif")
    extra = ["-xyz", "../grown.xyz"] if meta["grown"] else []
    s = settings_line(dict(meta, mask=False), meta["truth_basis"], meta["charge"], meta["mult"], meta["uhf"], 0, 0.01, 0,
                      "extinction shelx fixed 0.1" if meta["ext"] else "")
    t0 = time.perf_counter()
    F = mf.truth_amplitudes(exe, t, "model.cif", refl, s, extra, cpus)
    return F, time.perf_counter() - t0


def tsc_route(exe, d, meta, wfn, cpus, tag):
    """|F| of a density through the tsc: -cif + -dmin, then F(h) = sum_j sum_ops f_j(hR) T_j exp(2 pi i h.(Rx+t))."""
    t = d / tag
    shutil.copy(d / "model.cif", t / "model.cif")
    if wfn is not None:
        r = run(exe, ["-wfn", wfn, "-cif", "model.cif", "-dmin", str(meta["dmin"] * 0.98), "-acc", "2", "-cpus", str(cpus)], t)
        if r["rc"] != 0:
            raise RuntimeError("tsc route: " + first_error(r))
    ids, H, Ft = cs.read_tscb(t / "experimental.tscb")
    idx = {tuple(h): i for i, h in enumerate(H)}
    cell = meta["cell"]
    M = mf.cell_matrix(*cell)
    G = np.linalg.inv(M)
    _, atoms = read_cif_atoms(t / "model.cif")
    ops = mf.parse_ops([s.upper() for s in SG[meta["sg"]]])
    F = {}
    for h in [tuple(h) for h in json.loads((d / "refl.json").read_text())]:
        hv = np.array(h, float)
        s2 = (np.linalg.norm(hv @ G) / 2) ** 2
        tot = 0j
        for j, (lab, el, x) in enumerate(atoms):
            T = math.exp(-8 * math.pi ** 2 * u_of(el) * s2)
            for R, tt in ops:
                g = tuple(int(round(v)) for v in hv @ R)
                if g in idx:
                    f = Ft[idx[g], j]
                elif tuple(-v for v in g) in idx:
                    f = np.conj(Ft[idx[tuple(-v for v in g)], j])
                else:
                    raise RuntimeError("reflection %s missing from the tsc" % (g,))
                tot += f * T * np.exp(2j * math.pi * float(hv @ (R @ np.array(x) + tt)))
        F[h] = abs(tot)
    return F


def truth_correlated(exe, d, meta, cpus):
    t = d / "truth_cc"
    t.mkdir(exist_ok=True)
    M = mf.cell_matrix(*meta["cell"])
    _, atoms = read_cif_atoms(d / "model.cif")
    cs.write_xyz(t / "mol.xyz", [a[1] for a in atoms], np.array([a[2] for a in atoms]) @ M.T)
    (t / "cc.toml").write_text("threads = %d\n\n[scf]\ninput = \"mol.xyz\"\nmethod = \"%s\"\nbasis = \"%s\"\nmultiplicity = 1\n"
                               "spherical = true\noutput = [\"fchk\"]\nccsd_frozen_core = false\n" % (cpus, meta["truth"], meta["truth_basis"]))
    r = run(exe, ["-occ", "cc.toml", "-cif", "../model.cif", "-dmin", str(meta["dmin"] * 0.98), "-acc", "2", "-cpus", str(cpus)], t)
    if r["rc"] != 0 or not (t / "experimental.tscb").exists():
        raise RuntimeError("correlated truth: " + (first_error(r) or "no table written"))
    return tsc_route(exe, d, meta, None, cpus, "truth_cc")


def truth_pc(exe, d, meta, cpus):
    """Point-charge embedded HF truth: occ through -occ with [scf] point_charge_file (checked by occ_point_charge_check),
    Mulliken charges of the gas-phase molecule (PySCF, truth basis) on every image within 9 A, its tsc through the route."""
    from pyscf import gto, scf
    t = d / "truth_pc"
    t.mkdir(exist_ok=True)
    M = mf.cell_matrix(*meta["cell"])
    _, atoms = read_cif_atoms(d / "model.cif")
    frac = np.array([a[2] for a in atoms])
    els = [a[1] for a in atoms]
    X = frac @ M.T
    mol = gto.M(atom=[(e, tuple(x)) for e, x in zip(els, X)], basis=meta["truth_basis"], charge=meta["charge"], verbose=0)
    q = scf.RHF(mol).run().mulliken_pop(verbose=0)[1]
    pcs, chg = [], []
    for o, (R, tt) in enumerate(mf.parse_ops(SG[meta["sg"]])):
        for sh in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).T.reshape(-1, 3):
            if o == 0 and not sh.any():
                continue
            P = (frac @ R.T + tt + sh) @ M.T
            if np.linalg.norm(P.mean(0) - X.mean(0)) < 9.0:
                pcs += list(P)
                chg += list(q)
    (t / "charges.pc").write_text("%d\n" % len(chg) + "".join("%.6f %.6f %.6f %.6f\n" % (c, *p) for c, p in zip(chg, pcs)))
    cs.write_xyz(t / "mol.xyz", els, X)
    shutil.copy(d / "model.cif", t / "model.cif")
    info = dict(n_pc=len(chg))
    for tag, extra in (("gas", ""), ("emb", "point_charge_file = \"charges.pc\"\n")):
        (t / (tag + ".toml")).write_text("threads = %d\n\n[scf]\ninput = \"mol.xyz\"\nmethod = \"hf\"\nbasis = \"%s\"\ncharge = %d\n"
                                         "multiplicity = 1\nspherical = true\noutput = [\"fchk\"]\n%s" % (cpus, meta["truth_basis"], meta["charge"], extra))
        r = run(exe, ["-occ", tag + ".toml", "-cif", "model.cif", "-dmin", str(meta["dmin"] * 0.98), "-acc", "2", "-cpus", str(cpus)], t)
        if r["rc"] != 0:
            raise RuntimeError("embedded truth: " + first_error(r))
        shutil.move(str(t / "mol.owf.fchk"), str(t / (tag + ".fchk")))
        shutil.move(str(t / "experimental.tscb"), str(t / (tag + ".tscb")))
        rp = run(exe, ["-partition", tag + ".fchk"], t)
        m = re.search(r"Molecular dipole.*?:\s+(\S+)\s+(\S+)\s+(\S+)", rp["out"])
        info["dipole_" + tag] = [float(v) for v in m.groups()] if m else None
    shutil.copy(t / "emb.tscb", t / "experimental.tscb")
    return tsc_route(exe, d, meta, None, cpus, "truth_pc"), info


def occ_point_charge_check(exe, work, cpus):
    """Does -occ apply [scf] point_charge_file? Water HF energy and dipole with and without a +-0.5 e pair."""
    work = pathlib.Path(work)
    work.mkdir(parents=True, exist_ok=True)
    X = np.array([[0, 0, 0], [0.757, 0.586, 0], [-0.757, 0.586, 0]]) + 5.0
    cs.write_xyz(work / "w.xyz", ["O", "H", "H"], X)
    cs.write_cif(work / "w.cif", ["O", "H", "H"], X / 10.0, np.array([10.0, 10.0, 10.0]), ["O1", "H2", "H3"])
    (work / "pc.txt").write_text("2\n0.5 5.0 8.0 5.0\n-0.5 5.0 2.0 5.0\n")
    res = {}
    for tag, extra in (("plain", ""), ("pc", "point_charge_file = \"pc.txt\"\n")):
        (work / (tag + ".toml")).write_text("threads = %d\n\n[scf]\ninput = \"w.xyz\"\nmethod = \"hf\"\nbasis = \"def2-svp\"\n"
                                            "spherical = true\noutput = [\"fchk\"]\n%s" % (cpus, extra))
        r = run(exe, ["-occ", tag + ".toml", "-cif", "w.cif", "-dmin", "2", "-acc", "1"], work)
        occ_log = (work / "NoSpherA2_OCC.log").read_text(errors="replace") if (work / "NoSpherA2_OCC.log").exists() else ""
        m = re.findall(r"^total\s+(-?[\d.]+)", occ_log, re.M)
        A = fchk_arrays(work / (tag + ".owf.fchk")) if (work / (tag + ".owf.fchk")).exists() else {}
        res[tag] = dict(E=float(m[-1]) if m else None, rc=r["rc"], dipole=A["Dipole Moment"].tolist() if "Dipole Moment" in A else None,
                        pc_lines=[l for l in occ_log.split("\n") if "point" in l.lower()][:3])
    return res


# ---------------------------------------------------------------- one case
class Rec:
    def __init__(self):
        self.fail = []

    def check(self, oracle, ok, measured="", expected="", err="", lam=""):
        if not ok:
            self.fail.append(dict(oracle=oracle, measured=str(measured), expected=str(expected), error=err, lam=str(lam)))
        return ok


def fit_args(meta, cpus, settings="fit.txt"):
    a = ["-do_XCW", "-cif", "model.cif", "-hkl", "data.hkl", "-XCW_settings", settings, "-print_F", "-gflops", "-cpus", str(cpus),
         "-tune", "NOSPHERA2_XCW_GRID_TIME=1"]
    if meta["grown"]:
        a += ["-xyz", "grown.xyz"]
    if meta["mask"]:
        a += ["-mask", "mask.fab"]
    if meta["partition"]:
        a += [meta["partition"]]
    if meta["ri"]:
        a += ["-xcw_partition", "ri"]
    return a


def fit_dir(d, name, meta):
    f = d / name
    if f.exists():
        shutil.rmtree(f)
    f.mkdir()
    for x in ("model.cif", "data.hkl", "grown.xyz", "mask.fab", "model_p1.cif"):
        if (d / x).exists():
            shutil.copy(d / x, f / x)
    return f


def case_run(d, exe, cpus, checks):
    d = pathlib.Path(d)
    meta = json.loads((d / "case.json").read_text())
    R = Rec()
    res = dict(id=meta["id"], info={})
    if meta["fit_nbf"] is None or meta["truth_nbf"] is None:
        res["skipped"] = "no basis for an element"
        return res, R
    if meta["fit_nbf"] > FIT_NBF or meta["truth_nbf"] > TRUTH_NBF or meta["nrefl"] > MAX_REFL:
        res["skipped"] = "over budget: fit nbf %s, truth nbf %s, %d reflections" % (meta["fit_nbf"], meta["truth_nbf"], meta["nrefl"])
        return res, R
    refl = [tuple(h) for h in json.loads((d / "refl.json").read_text())]
    if "ecp" in meta["tags"]:
        # a def2 set beyond Kr leaves the core to an ECP that XCW does not apply: the run has to refuse it, cleanly
        (d / "data.hkl").write_text("".join("%4d%4d%4d%8.2f%8.2f\n" % (*h, 100.0, 1.0) for h in refl))
        f = fit_dir(d, "fit", meta)
        (f / "fit.txt").write_text(settings_line(meta, meta["fit_basis"], meta["charge"], meta["mult"], meta["uhf"], 0, 0.01, 0.01))
        r = run(exe, fit_args(meta, cpus), f)
        refused = "applies no ECPs" in (r["log"] + r["out"])
        res["fit"] = dict(rc=r["rc"], wall=r["wall"], rows=lambda_rows(r["log"]), blocks=scf_blocks(r["scf"]), gflops=gflops(r["log"]), grid=None)
        R.check("ecp_basis_refused", r["rc"] not in (0, "timeout") and isinstance(r["rc"], int) and r["rc"] > 0 and refused,
                "rc %s, %s" % (r["rc"], "refused" if refused else "no refusal"), "a clean refusal of the ECP basis", first_error(r))
        return res, R
    t0 = time.perf_counter()
    try:
        if meta["truth"] == "hf":
            F_true, tw = truth_hf(exe, d, meta, cpus)
        elif meta["truth"] == "pc":
            F_true, info = truth_pc(exe, d, meta, cpus)
            res["info"]["pc"] = info
        else:
            F_true = truth_correlated(exe, d, meta, cpus)
    except Exception as e:
        R.check("truth", False, repr(e)[:200], "truth made", repr(e)[:300])
        res["error"] = "truth: " + repr(e)[:300]
        return res, R
    res["truth_wall"] = time.perf_counter() - t0
    k, g, p, b = cs.NOISE[meta["noise"]] if hasattr(cs, "NOISE") else NOISE[meta["noise"]]
    (d / "data.hkl").write_text("".join(mf.observe(F_true, refl, k, g, p, b, 31)))
    (d / "truth_F.json").write_text(json.dumps([[*h, F_true[h]] for h in refl]))
    if meta["mask"]:
        # a solvent-like contribution: two Gaussian blobs of 3 electrons at void positions, B = 30 A^2; the data are
        # |F_mol + F_mask| with F_mol's phase from the truth's -print_F, the fit reads F_mask from the .fab
        sc, Ff = read_fcalc(d / "truth" / "NA2_0000000_Fcalc.txt")
        G = np.linalg.inv(mf.cell_matrix(*meta["cell"]))
        fab, Fm = [], {}
        for h in refl:
            hv = np.array(h, float)
            s2 = (np.linalg.norm(hv @ G) / 2) ** 2
            v = sum(3.0 * math.exp(-30.0 * s2) * np.exp(2j * math.pi * float(hv @ np.array(x0))) for x0 in ((0.5, 0.5, 0.5), (0.0, 0.5, 0.0)))
            fab.append("%4d%4d%4d %12.6f %12.6f\n" % (*h, v.real, v.imag))
            Fm[h] = abs(F_true[h] * np.exp(1j * math.radians(Ff[h][2])) + v)
        (d / "mask.fab").write_text("".join(fab))
        F_true = Fm
        (d / "data.hkl").write_text("".join(mf.observe(F_true, refl, k, g, p, b, 31)))
        (d / "truth_F.json").write_text(json.dumps([[*h, F_true[h]] for h in refl]))
    q, m, uhf = meta["charge"], meta["mult"], meta["uhf"]
    if meta["wrong"]:
        if meta["wrong"][0] == "charge":
            q = meta["wrong"][1]
        else:
            m, uhf = meta["wrong"][1], meta["wrong"][1] > 1
    end, step, extra = (0.1, 0.01, "gaussian_halt") if meta["halt"] else (0.04, 0.01, "")
    if meta["ext"]:
        extra += " extinction shelx"
    f = fit_dir(d, "fit", meta)
    (f / "fit.txt").write_text(settings_line(meta, meta["fit_basis"], q, m, uhf, 0, step, end, extra.strip()))
    r = run(exe, fit_args(meta, cpus), f)
    rows, blocks = lambda_rows(r["log"]), scf_blocks(r["scf"])
    res["fit"] = dict(rc=r["rc"], wall=r["wall"], rows=rows, blocks=blocks, gflops=gflops(r["log"]),
                      shares=sum(float(v) for v in re.findall(r"XCW grid F shares ([\d.eE+-]+) ms", r["log"])) / 1000.0,
                      grid_density=sum(float(v) for v in re.findall(r"XCW grid F density ([\d.eE+-]+) ms", r["log"])) / 1000.0,
                      grid=int(re.findall(r"Generated total of (\d+) grid", r["log"])[-1]) if re.findall(r"Generated total of (\d+) grid", r["log"]) else None)
    err = first_error(r)
    if meta["wrong"]:
        msg = "mismatch reported" if re.search(r"(?i)(charge|multiplicit|electron).*(mismatch|differ|inconsisten|does not match)", r["log"] + r["out"]) else "silent"
        res["info"]["wrong_model"] = dict(rc=r["rc"], rows=len(rows), message=msg, err=err)
        R.check("wrong_model_reported", r["rc"] != "timeout" and (r["rc"] != 0 or msg != "silent"),
                "rc %s, %d rows, %s" % (r["rc"], len(rows), msg), "clean failure or a reported mismatch", err)
        return res, R
    R.check("1_exit", r["rc"] == 0, r["rc"], 0, err)
    if r["rc"] == 0 and err:
        R.check("1_exception_text", False, err[:80], "none", err)
    if any(x.get("nan") for x in rows) or any(bk["nan"] for bk in blocks):
        R.check("2_nan", False, "nan in rows or SCF.log", "finite")
    nplanned = int(round(end / step)) + 1
    halted = re.search(r"(?i)(halting|halt).*(minimum|stop)|A\^2 is still falling", r["log"]) is not None
    converged = [bk for bk in blocks if bk["converged"]]
    res["info"]["n_rows"], res["info"]["n_planned"] = len(rows), nplanned
    if r["rc"] == 0:
        R.check("4_every_step_converged_or_halted", len(rows) >= (2 if meta["halt"] else nplanned) or halted or "unable to converge" in r["log"],
                "%d rows of %d" % (len(rows), nplanned), "all rows, or an explicit halt")
        if "unable to converge" in r["log"]:
            R.check("4_scan_stopped_unconverged", False, re.search(r"XCW: unable to converge lambda [\d.]+", r["log"]).group(0), "converged", lam=rows[-1]["lam"] if rows else 0)
        slow = [bk for bk in blocks if bk["iters"] >= 100]
        if slow:
            R.check("4_max_iter", False, "%d solves hit max_iter" % len(slow), "< 100 iterations", lam=slow[0]["lam"])
    for fx in fcalc_files(f):
        bad = [l for l in fx.read_text().splitlines()[1:] if len(l.split()) > 6 and not all(math.isfinite(float(v)) for v in l.split()[5:7])]
        if bad:
            R.check("2_nan_fcalc", False, "%s: %d rows" % (fx.name, len(bad)), "finite F_calc and phase")
    if len(rows) >= 2:
        R.check("5_criterion_falls", rows[-1]["crit"] < rows[0]["crit"], "%.4f -> %.4f" % (rows[0]["crit"], rows[-1]["crit"]), "falls")
    fc = fcalc_files(f)
    if len(fc) >= 1:
        Rt = []
        for fx in fc:
            sc, F = read_fcalc(fx)
            Rt.append((float(fx.name.split("_")[1]) / 1e6, r_truth(F, F_true)))
        res["info"]["R_truth"] = Rt
        if len(Rt) >= 2:
            R.check("5_moves_towards_truth", Rt[-1][1] <= Rt[0][1] * 1.0001, "R_truth %.5f -> %.5f" % (Rt[0][1], Rt[-1][1]), "not larger at the halting lambda")
            best = min(Rt, key=lambda v: v[1])
            res["info"]["gap_closed"] = (Rt[0][1] - Rt[-1][1]) / Rt[0][1]
            res["info"]["best_lambda"] = best[0]
            R.check("5_past_the_truth_minimum", Rt[-1][1] <= best[1] * 1.02 + 1e-5, "R_truth %.5f at halt, %.5f at lambda %g" % (Rt[-1][1], best[1], best[0]),
                    "halting R within 2 % of the minimum along the scan")
    last = sorted(f.glob("NA2_*.fchk"))
    if last and r["rc"] == 0:
        rp = run(exe, ["-acc", "3"] + ([meta["partition"]] if meta["partition"] else []) + ["-partition", last[-1].name], f)
        ne = re.findall(r"^\s*(?:Becke|Hirshfeld|TVFC|TFVC|MBIS|EMBIS):\s+([-\d.eE+]+)", rp["out"] + rp["log"], re.M)
        if ne:
            res["info"]["ne_fit"] = float(ne[-1])
            R.check("6_electron_count", abs(float(ne[-1]) - meta["nel_molecule"]) <= 2e-3, ne[-1], meta["nel_molecule"])
    if "p1x" in meta["tags"] and r["rc"] == 0:
        f1 = fit_dir(d, "p1x", meta)
        shutil.copy(d / "model_p1.cif", f1 / "model.cif")
        mm = dict(meta, grown=False)
        (f1 / "fit.txt").write_text(settings_line(mm, meta["fit_basis"], q, m, uhf, 0, 0.01, 0, "extinction shelx" if meta["ext"] else ""))
        r1 = run(exe, fit_args(mm, cpus), f1)
        rows1 = lambda_rows(r1["log"])
        if rows1 and rows:
            dE = abs(rows1[0]["E"] - rows[0]["E"])
            res["info"]["p1x_dE"] = dE
            R.check("7_p1_vs_sg_energy", dE <= 1e-7, "%.2e Eh" % dE, "<= 1e-7 Eh")
            s0, F0 = read_fcalc(fc[0])
            s1, F1 = read_fcalc(f1 / "NA2_0000000_Fcalc.txt")
            keys = [k for k in F0 if k in F1]
            dF = max(abs(F0[k][1] - F1[k][1]) for k in keys) / max(F0[k][1] for k in keys) if keys else float("nan")
            res["info"]["p1x_dF"] = dF
            R.check("7_p1_vs_sg_fcalc", dF <= 1e-4, "%.2e relative, %d of %d reflections matched" % (dF, len(keys), len(F0)), "<= 1e-4")
        else:
            R.check("7_p1_vs_sg_run", False, "rc %s" % r1["rc"], "both ran", first_error(r1))
    if "det" in meta["tags"] and "det" in checks and r["rc"] == 0 and rows:
        f2 = fit_dir(d, "cpus1", meta)
        shutil.copy(f / "fit.txt", f2 / "fit.txt")
        r2 = run(exe, fit_args(meta, 1), f2)
        rows2 = lambda_rows(r2["log"])
        if rows2 and len(rows2) == len(rows):
            dE = max(abs(a["E"] - b2["E"]) for a, b2 in zip(rows, rows2))
            res["info"]["det_dE"] = dE
            R.check("8_cpus1_vs_all", dE <= 1e-8, "%.2e Eh" % dE, "<= 1e-8 Eh over the scan")
        else:
            R.check("8_cpus1_vs_all", False, "%d vs %d rows" % (len(rows2), len(rows)), "same scan")
        for tag, ex, args2 in (("save", "save_eri eri.bin", []), ("incremental", "", ["-xcw_incremental"])):
            f3 = fit_dir(d, tag, meta)
            (f3 / "fit.txt").write_text(settings_line(meta, meta["fit_basis"], q, m, uhf, 0, step, end, (extra + " " + ex).strip()))
            r3 = run(exe, fit_args(meta, cpus) + args2, f3)
            if tag == "save":
                (f3 / "fit.txt").write_text(settings_line(meta, meta["fit_basis"], q, m, uhf, 0, step, end, (extra + " read_eri eri.bin").strip()))
                r3 = run(exe, fit_args(meta, cpus), f3)
            rows3 = lambda_rows(r3["log"])
            if rows3 and len(rows3) == len(rows):
                dE = max(abs(a["E"] - b3["E"]) for a, b3 in zip(rows, rows3))
                res["info"]["det_" + tag] = dE
                R.check("8_" + tag, dE <= (1e-9 if tag == "save" else 1e-6), "%.2e Eh" % dE, "<= %s Eh" % ("1e-9" if tag == "save" else "1e-6"))
            else:
                R.check("8_" + tag, False, "rc %s, %d vs %d rows" % (r3["rc"], len(rows3), len(rows)), "same scan", first_error(r3))
    return res, R


def cmd_run(a):
    root = pathlib.Path(a.dir)
    exe = pathlib.Path(a.exe).resolve()
    dirs = sorted(p for p in root.iterdir() if (p / "case.json").exists())
    if a.only:
        dirs = [p for p in dirs if re.search(a.only, p.name)]
    out = root / ("results_%s.jsonl" % a.tag)
    done = set()
    if out.exists() and not a.redo:
        done = {json.loads(l)["id"] for l in out.read_text().split("\n") if l.strip()}
    from concurrent.futures import ThreadPoolExecutor
    checks = set(a.checks.split(","))

    def one(d):
        if d.name in done:
            return
        t0 = time.perf_counter()
        try:
            res, R = case_run(d, exe, a.cpus, checks)
        except Exception as e:
            res, R = dict(id=d.name, info={}, error="harness: %r" % e), Rec()
            R.check("harness", False, repr(e)[:200], "")
        res["fail"] = R.fail
        res["case_wall"] = time.perf_counter() - t0
        with open(out, "a") as fh:
            fh.write(json.dumps(res) + "\n")
        print("%-44s %7.1f s %s" % (d.name, res["case_wall"], "SKIP " + res["skipped"] if "skipped" in res else
                                    ("ok" if not R.fail else "FAIL " + ",".join(sorted({x["oracle"] for x in R.fail})))), flush=True)

    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(one, dirs))


# ---------------------------------------------------------------- PySCF, oracle 3
GAUSS_ORDER = {}


def fchk_arrays(p):
    t = pathlib.Path(p).read_text().split("\n")
    out, i = {}, 0
    while i < len(t):
        l = t[i]
        m = re.match(r"^(.{40})\s+([IR])\s+N=\s+(\d+)", l)
        if m:
            n, typ, vals = int(m.group(3)), m.group(2), []
            i += 1
            while len(vals) < n:
                vals += t[i].split()
                i += 1
            out[m.group(1).strip()] = np.array(vals, float if typ == "R" else int)
            continue
        m = re.match(r"^(.{40})\s+([IR])\s+(\S+)$", l)
        if m:
            out[m.group(1).strip()] = float(m.group(3)) if m.group(2) == "R" else int(m.group(3))
        i += 1
    return out


def pyscf_from_fchk(p):
    """A PySCF Mole with the fchk's own basis, and its MO coefficients in PySCF's AO order."""
    from pyscf import gto
    A = fchk_arrays(p)
    Zs, X = A["Atomic numbers"], A["Current cartesian coordinates"].reshape(-1, 3)
    st, npr, s2a = A["Shell types"], A["Number of primitives per shell"], A["Shell to atom map"]
    ex, co = A["Primitive exponents"], A["Contraction coefficients"]
    basis, perm, k, off = {}, [], 0, 0
    atoms = [("%s%d" % (cs.SYM[z], i), tuple(x * BOHR)) for i, (z, x) in enumerate(zip(Zs, X))]
    per_atom = {i: [] for i in range(len(Zs))}
    for s, n, at in zip(st, npr, s2a):
        l = abs(int(s))
        per_atom[at - 1].append([l] + [[ex[k + j], co[k + j]] for j in range(n)])
        k += n
    shells_in_mol_order = []
    for i in range(len(Zs)):
        basis["%s%d" % (cs.SYM[Zs[i]], i)] = gto.basis.parse_nwchem.convert_basis_to_nwchem(cs.SYM[Zs[i]], []) if False else per_atom[i]
    mol = gto.M(atom=atoms, basis=basis, charge=int(A["Charge"]), spin=int(A["Multiplicity"]) - 1, cart=False, unit="Angstrom", verbose=0)
    # Gaussian pure order m = 0, +1, -1, +2, -2, ...; p is x, y, z in both
    for s in st:
        l = abs(int(s))
        if l == 1:
            perm += [off, off + 1, off + 2]
        elif l == 0:
            perm += [off]
        else:
            g = [0] + [v for m in range(1, l + 1) for v in (m, -m)]
            pos = {m: off + j for j, m in enumerate(g)}
            perm += [pos[m] for m in range(-l, l + 1)]
        off += 1 if l == 0 else (3 if l == 1 else 2 * l + 1)
    nbf = off
    Ca = A["Alpha MO coefficients"].reshape(-1, nbf).T[perm]
    Cb = A["Beta MO coefficients"].reshape(-1, nbf).T[perm] if "Beta MO coefficients" in A else Ca
    return mol, Ca, Cb, int(A["Number of alpha electrons"]), int(A["Number of beta electrons"])


def s2_of(mol, Ca, Cb, na, nb):
    S = mol.intor("int1e_ovlp")
    o = Ca[:, :na].T @ S @ Cb[:, :nb]
    sz = 0.5 * (na - nb)
    return sz * (sz + 1) + nb - float((o ** 2).sum())


def cmd_pyscf(a):
    from pyscf import scf
    root = pathlib.Path(a.dir)
    res = cs.load_results(root, a.tag) if hasattr(cs, "load_results") else {}
    rows = []
    for d in sorted(p for p in root.iterdir() if (p / "case.json").exists()):
        meta = json.loads((d / "case.json").read_text())
        f0 = d / "fit" / "NA2_0000000.fchk"
        if "pyscf" not in meta["tags"] or not f0.exists():
            continue
        mol, Ca, Cb, na, nb = pyscf_from_fchk(f0)
        if any(cs.Z[e] > 36 for e in meta["molecule"]) and "ecp" in meta["tags"]:
            rows.append(dict(id=meta["id"], note="ECP basis: the fchk carries no ECP, PySCF comparison skipped"))
            continue
        uhf = meta["uhf"]
        m = scf.UHF(mol) if uhf else scf.RHF(mol)
        m.conv_tol, m.max_cycle = 1e-11, 300
        dm0 = None
        S = mol.intor("int1e_ovlp")
        if uhf:
            dm0 = (Ca[:, :na] @ Ca[:, :na].T, Cb[:, :nb] @ Cb[:, :nb].T)
        else:
            dm0 = 2 * Ca[:, :na] @ Ca[:, :na].T
        E = m.kernel(dm0)
        E_fresh = (scf.UHF(mol) if uhf else scf.RHF(mol)).set(conv_tol=1e-11, max_cycle=300).kernel()
        rr = res.get(meta["id"], {}).get("fit", {}).get("rows", [])
        E_x = rr[0]["E"] if rr else None
        row = dict(id=meta["id"], stratum=meta["stratum"], basis=meta["fit_basis"], mult=meta["mult"], uhf=uhf, nbf=mol.nao,
                   E_xcw=E_x, E_pyscf_from_xcw_guess=E, E_pyscf_fresh=E_fresh, dE=None if E_x is None else E_x - E,
                   dE_fresh=None if E_x is None else E_x - E_fresh)
        if uhf:
            row["s2_xcw"] = s2_of(mol, Ca, Cb, na, nb)
            row["s2_pyscf"] = float(m.spin_square()[0])
            row["s2_exact"] = (meta["mult"] ** 2 - 1) / 4
        rows.append(row)
        print(json.dumps(row), flush=True)
    (root / "pyscf_lambda0.json").write_text(json.dumps(rows, indent=1))


# ---------------------------------------------------------------- tables
def cmd_tables(a):
    root = pathlib.Path(a.dir)
    res = cs.load_results(root, a.tag)
    metas = {p.name: json.loads((p / "case.json").read_text()) for p in root.iterdir() if (p / "case.json").exists()}
    causes = json.loads(pathlib.Path(a.causes).read_text()) if pathlib.Path(a.causes).exists() else []
    walls = {}
    for k, r in res.items():
        if r.get("fit", {}).get("rc") == 0:
            walls.setdefault(metas[k]["size_class"], []).append(r["fit"]["wall"])
    med = {k: float(np.median(v)) for k, v in walls.items()}
    rows = []
    for k, r in sorted(res.items()):
        m = metas[k]
        fails = list(r.get("fail", []))
        if r.get("fit", {}).get("rc") == 0 and r["fit"]["wall"] > 10 * med[m["size_class"]]:
            fails.append(dict(oracle="1_timeout_10x_median", measured="%.1f s" % r["fit"]["wall"], expected="<= %.1f s" % (10 * med[m["size_class"]]), error="", lam=""))
        for f in fails:
            cause = "unclassified"
            for c in causes:
                if re.search(c["match_oracle"], f["oracle"]) and re.search(c.get("match_case", "."), k) and \
                        re.search(c.get("match_error", "."), f.get("error", "") + " " + f.get("measured", "")):
                    cause = c["cause"]
                    break
            rows.append([cause, k, m["stratum"], " ".join(sorted(set(m["molecule"] or m["asym_elements"]), key=lambda e: cs.Z[e])),
                         "%d/%d" % (m["charge"], m["mult"]), "uhf" if m["uhf"] else "rhf", m["fit_basis"], m["sg"] + (" grown" if m["grown"] else "") + (" mask" if m["mask"] else ""),
                         (m["partition"] or "-hirshfeld").lstrip("-") + (" ri" if m["ri"] else ""), f.get("lam", ""), f["oracle"], f["measured"], f["expected"],
                         f.get("error", "").replace("\t", " ")[:200]])
    rows.sort(key=lambda x: (x[0], x[1]))
    hdr = ["root_cause", "case", "stratum", "elements", "charge/mult", "rhf/uhf", "basis", "cell", "partition", "lambda", "oracle", "measured", "expected", "first_error_line"]
    with open(root / "xcw_failures.tsv", "w") as fh:
        fh.write("\t".join(hdr) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))
    with open(root / "xcw_skipped.tsv", "w") as fh:
        fh.write("case\treason\n" + "".join("%s\t%s\n" % (k, r["skipped"]) for k, r in sorted(res.items()) if "skipped" in r))
    farm = cs.load_results(root, a.farm_tag) if a.farm_tag else {}
    th = ["case", "stratum", "size_class", "asym_atoms", "molecule_atoms", "fit_nbf", "reflections", "grid_points", "sg", "partition", "threads",
          "wall_fit", "eri_setup", "initial_guess", "scf_iterations_total", "jk_occ_per_build", "fock_builds", "hessian_products",
          "sf_and_perturbation", "sf_calls", "partition_weights", "tscb_write", "lambda_steps", "iterations_per_lambda", "farm_wall_fit"]
    trows = []
    for k, r in sorted(res.items()):
        fit = r.get("fit")
        if not fit or fit["rc"] != 0:
            continue
        m, g = metas[k], fit["gflops"]
        gv = lambda n: next((v for k2, v in g.items() if n.startswith(k2) or k2.startswith(n)), (0, 0.0))
        fb = sum(b["fock"] or 0 for b in fit["blocks"])
        hp = sum(b["hess"] or 0 for b in fit["blocks"])
        occ_fb = gv("XCW Fock build (OCC)")
        jk = gv("XCW stored-ERI J/K")
        weights = (0, fit.get("shares", 0.0))
        fr = farm.get(k, {}).get("fit")
        trows.append([k, m["stratum"], m["size_class"], m["n_asym"], len(m["molecule"]), m["fit_nbf"], m["nrefl"], fit.get("grid"), m["sg"],
                      (m["partition"] or "-hirshfeld").lstrip("-") + (" ri" if m["ri"] else ""), a.cpus, "%.2f" % fit["wall"],
                      "%.3f" % gv("XCW two-electron integrals")[1], "%.3f" % gv("XCW initial guess")[1], "%.3f" % gv("XCW SCF iteration")[1],
                      "%.4f" % ((occ_fb[1] + jk[1]) / max(occ_fb[0] + jk[0], 1)), fb, hp,
                      "%.3f" % gv("XCW structure factors + perturbation")[1], gv("XCW structure factors + perturbation")[0], "%.3f" % weights[1],
                      "%.3f" % gv("XCW tscb")[1], len(fit["rows"]), " ".join(str(b["iters"]) for b in fit["blocks"]),
                      "%.2f" % fr["wall"] if fr and fr["rc"] == 0 else ""])
    with open(root / "xcw_timing.tsv", "w") as fh:
        fh.write("\t".join(th) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in trows))
    lines = ["# XCW timing summary (%d cases with a fit)" % len(trows)]
    tot = sum(float(r[11]) for r in trows)
    lines.append("setting 1, one process x %d threads: %d fits in %.0f s, %.1f fits/h" % (a.cpus, len(trows), tot, 3600 * len(trows) / max(tot, 1e-9)))
    both = [r for r in trows if r[24]]
    if both:
        w1, w2 = sum(float(r[11]) for r in both), sum(float(r[24]) for r in both)
        lines.append("on the %d fits run both ways: setting 1 %.0f s -> %.1f fits/h; setting 2 (%d copies x %d threads) sum of walls %.0f s -> %.1f fits/h (%.2fx)"
                     % (len(both), w1, 3600 * len(both) / w1, a.farm_copies, a.farm_threads, w2, 3600 * len(both) * a.farm_copies / w2, w1 * a.farm_copies / w2))
    for sc in ["tiny", "small", "medium", "large"]:
        rs = [r for r in trows if r[2] == sc]
        if not rs:
            continue
        parts = {"eri_setup": sum(float(r[12]) for r in rs), "scf_iter_minus_sf": sum(float(r[14]) - float(r[18]) for r in rs),
                 "sf_and_perturbation": sum(float(r[18]) for r in rs), "tscb_write": sum(float(r[21]) for r in rs),
                 "other": sum(float(r[11]) - float(r[12]) - float(r[14]) - float(r[21]) for r in rs)}
        t = sum(parts.values())
        lines.append("%-7s n=%3d  " % (sc, len(rs)) + "  ".join("%s %4.1f%%" % (k2, 100 * v / max(t, 1e-9)) for k2, v in parts.items()) + "  -> dominant: " + max(parts, key=parts.get))
    for xn, xi in (("fit_nbf", 5), ("reflections", 6), ("grid_points", 7)):
        x = np.array([float(r[xi]) for r in trows if r[xi]])
        y = np.array([float(r[11]) for r in trows if r[xi]])
        if len(x) > 4:
            bb, la = np.polyfit(np.log(x), np.log(y), 1)
            lines.append("fit wall vs %-12s: t = %.3g * x^%.2f (n=%d)" % (xn, math.exp(la), bb, len(x)))
    (root / "xcw_timing_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(len(rows), "failure rows")


def cmd_subset(a):
    """The default-set inputs for XcwChemspaceTests: model, data, settings, grown molecule, the truth |F|, and per case
    its kind (fit, or ecp for a refusal) and the number of lambda rows the fit has to report."""
    src, dst = pathlib.Path(a.dir), pathlib.Path(a.to)
    dst.mkdir(parents=True, exist_ok=True)
    lines = []
    for p in sorted(src.iterdir()):
        if not (p / "case.json").exists() or not (p / "fit" / "fit.txt").exists():
            continue
        m = json.loads((p / "case.json").read_text())
        if m["wrong"]:
            continue
        q = dst / m["id"]
        q.mkdir(exist_ok=True)
        for x in ("model.cif", "data.hkl", "grown.xyz"):
            if (p / x).exists():
                shutil.copy(p / x, q / x)
        (q / "fit.txt").write_text((p / "fit" / "fit.txt").read_text())
        kind = "ecp" if "ecp" in m["tags"] else "fit"
        if kind == "fit":
            (q / "truth_F.txt").write_text("".join("%d %d %d %.6f\n" % tuple(v) for v in json.loads((p / "truth_F.json").read_text())))
        planned = len(fcalc_files(p / "fit"))
        lines.append("%s %s %d %s" % (m["id"], kind, planned, (m["partition"] or "-") + (",-xcw_partition,ri" if m["ri"] else "")))
    (dst / "cases.txt").write_text("# id kind lambda_rows extra_flags(comma separated, - for none)\n" + "\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    g = sp.add_parser("generate")
    g.add_argument("--out", required=True)
    g.add_argument("--set", choices=["full", "default"], default="full")
    g.add_argument("--seed", type=int, default=20261128)
    r = sp.add_parser("run")
    r.add_argument("--dir", required=True)
    r.add_argument("--exe", required=True)
    r.add_argument("--cpus", type=int, default=os.cpu_count())
    r.add_argument("--jobs", type=int, default=1)
    r.add_argument("--tag", default="all")
    r.add_argument("--only", default="")
    r.add_argument("--redo", action="store_true")
    r.add_argument("--checks", default="det")
    p = sp.add_parser("pyscf")
    p.add_argument("--dir", required=True)
    p.add_argument("--tag", default="all")
    t = sp.add_parser("tables")
    t.add_argument("--dir", required=True)
    t.add_argument("--tag", default="all")
    t.add_argument("--cpus", type=int, default=os.cpu_count())
    t.add_argument("--farm_tag", default="")
    t.add_argument("--farm_copies", type=int, default=4)
    t.add_argument("--farm_threads", type=int, default=1)
    t.add_argument("--causes", default=str(REPO / "tests" / "xcw_chemspace" / "root_causes.json"))
    s = sp.add_parser("subset")
    s.add_argument("--dir", required=True)
    s.add_argument("--to", required=True)
    a = ap.parse_args()
    dict(generate=cmd_generate, run=cmd_run, pyscf=cmd_pyscf, tables=cmd_tables, subset=cmd_subset)[a.cmd](a)


if __name__ == "__main__":
    main()
