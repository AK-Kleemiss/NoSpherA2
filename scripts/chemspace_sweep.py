#!/usr/bin/env python3
"""Chemical-space sweep of the tsc pipeline: generate, run, check, tabulate.

    python scripts/chemspace_sweep.py generate --out sweep [--set full|default] [--seed 20261128]
    python scripts/chemspace_sweep.py run --dir sweep --exe build/release-linux/bin/NoSpherA2 [--cpus 4] [--jobs 1]
    python scripts/chemspace_sweep.py pyscf --dir sweep --exe ...      # oracles 7 and 8 on the cases marked pyscf
    python scripts/chemspace_sweep.py tables --dir sweep               # chemspace_failures.tsv, chemspace_timing.tsv
    python scripts/chemspace_sweep.py subset --dir sweep --to tests/chemspace/cases   # the default ctest inputs

See tests/chemspace/README.md for the strata, the oracles and their tolerances.
"""
import argparse, json, math, os, pathlib, random, re, shutil, subprocess, sys, time
import numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent
BASIS_DIR = pathlib.Path(os.environ.get("DUSK_BASIS_DIR", REPO / "dusk" / "data" / "basis"))
SYM = ["X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
       "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
       "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
       "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
       "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U"]
Z = {s: i for i, s in enumerate(SYM)}
# covalent radii (Cordero 2008), Angstrom
RCOV = {1: .31, 2: .28, 3: 1.28, 4: .96, 5: .84, 6: .76, 7: .71, 8: .66, 9: .57, 10: .58, 11: 1.66, 12: 1.41, 13: 1.21, 14: 1.11,
        15: 1.07, 16: 1.05, 17: 1.02, 18: 1.06, 19: 2.03, 20: 1.76, 21: 1.70, 22: 1.60, 23: 1.53, 24: 1.39, 25: 1.39, 26: 1.32,
        27: 1.26, 28: 1.24, 29: 1.32, 30: 1.22, 31: 1.22, 32: 1.20, 33: 1.19, 34: 1.20, 35: 1.20, 36: 1.16}
for z_ in range(37, 93):
    RCOV[z_] = 1.45 if z_ < 57 or z_ > 71 else 1.90
RCOV.update({37: 2.20, 38: 1.95, 53: 1.39, 54: 1.40, 55: 2.44, 56: 2.15, 57: 2.07, 80: 1.32, 78: 1.36, 79: 1.36, 47: 1.45, 46: 1.39})
BOHR = 0.529177210903
DFT_GRID = "dft_grid_min_angular = 86\ndft_grid_max_angular = 110\ndft_grid_radial_precision = 1e-4\n"
PARTS = ["becke", "tfvc", "mbis", "embis"]
PART_FLAG = {"hirshfeld": [], "becke": ["-Becke"], "tfvc": ["-TFVC"], "mbis": ["-mbis"], "embis": ["-embis"]}
SIZE_CLASSES = [(5, "tiny"), (20, "small"), (60, "medium"), (150, "large"), (10 ** 9, "scaling")]
NBF_BUDGET, SCALING_NBF_BUDGET, WALL_CAP = 1500, 3000, 1800.0


def size_class(n):
    for lim, name in SIZE_CLASSES:
        if n <= lim:
            return name


# ---------------------------------------------------------------- basis data
_basis_cache = {}


def basis_gbs(name):
    """{symbol: {"nbf": spherical functions, "ecp": core electrons}} of DUSK's <name>.gbs; {} without the file."""
    if name not in _basis_cache:
        data, cur, skip = {}, None, 0
        p = BASIS_DIR / (name + ".gbs")
        for line in (p.read_text().splitlines() if p.exists() else []):
            if skip:
                skip -= 1
                continue
            t = line.split()
            if not t or t[0].startswith("!"):
                continue
            if t[0] == "****":
                cur = None
            elif len(t) == 3 and t[0].endswith("-ECP"):
                data.setdefault(t[0][:-4].capitalize(), {"nbf": 0})["ecp"] = int(t[2])
            elif len(t) == 2 and t[1] == "0" and t[0].isalpha():
                # a second "El 0" heads the element's ECP block
                cur = None if t[0].capitalize() in data else t[0].capitalize()
                if cur:
                    data[cur] = {"nbf": 0, "ecp": 0}
            elif cur and len(t) == 3 and t[0].isalpha() and t[1].isdigit():
                data[cur]["nbf"] += sum(2 * "SPDFGHIK".index(c) + 1 for c in t[0].upper())
                skip = int(t[1])
        _basis_cache[name] = data
    return _basis_cache[name]


def nbf_of(elements, basis):
    data, n = basis_gbs(basis), 0
    for e in elements:
        if e not in data:
            return None
        n += data[e]["nbf"]
    return n


def ecp_core(e, basis):
    return basis_gbs(basis).get(e, {}).get("ecp", 0)


# ---------------------------------------------------------------- geometry helpers
def rotation(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def from_rdkit(smiles, seed):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    if AllChem.EmbedMolecule(m, p) != 0:
        p.useRandomCoords = True
        AllChem.EmbedMolecule(m, p)
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=500)
    except Exception:
        pass
    els = [a.GetSymbol() for a in m.GetAtoms()]
    X = m.GetConformer().GetPositions()
    return els, np.array(X), Chem.GetFormalCharge(m)


def ligand(kind, M, direction, d):
    u = direction / np.linalg.norm(direction)
    v = np.cross(u, [0.3, 0.5, 0.81])
    v /= np.linalg.norm(v)
    w = np.cross(u, v)
    p = M + d * u
    if kind in ("F", "Cl", "Br", "I", "O", "H", "S"):
        return [kind], [p]
    if kind == "CO":
        return ["C", "O"], [p, p + 1.13 * u]
    if kind == "CN":
        return ["C", "N"], [p, p + 1.16 * u]
    if kind == "NH3":
        hs = [p + 0.34 * u + 0.95 * (math.cos(t) * v + math.sin(t) * w) for t in (0, 2.094, 4.189)]
        return ["N", "H", "H", "H"], [p] + hs
    if kind == "OH2":
        hs = [p + 0.55 * u + 0.76 * s * v for s in (1, -1)]
        return ["O", "H", "H"], [p] + hs
    raise ValueError(kind)


GEOMS = {"oct": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
         "tet": [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)],
         "sqp": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)],
         "lin": [(0, 0, 1), (0, 0, -1)],
         "tri": [(1, 0, 0), (-0.5, 0.866, 0), (-0.5, -0.866, 0)]}


def complex_(M, geom, ligs, d):
    els, X = [M], [np.zeros(3)]
    dirs = GEOMS[geom]
    if isinstance(ligs, str):
        ligs = [ligs] * len(dirs)
    for L, dv in zip(ligs, dirs):
        e, p = ligand(L, np.zeros(3), np.array(dv, float), d)
        els += e
        X += p
    return els, np.array(X)


def metallocene(M, d=1.65):
    els, X = [M], [np.zeros(3)]
    for s in (1, -1):
        for k in range(5):
            t = 2 * math.pi * k / 5 + (0 if s > 0 else math.pi / 5)
            c = np.array([1.21 * math.cos(t), 1.21 * math.sin(t), s * d])
            els += ["C", "H"]
            X += [c, c + np.array([1.08 * math.cos(t), 1.08 * math.sin(t), 0.0])]
    return els, np.array(X)


def mindless(rng, n, pool, weights):
    """Random element draws placed by covalent radii, rejected on clashes: odd geometries on purpose."""
    els = list(rng.choice(pool, size=n, p=weights))
    X = [np.zeros(3)]
    for i in range(1, n):
        for _ in range(500):
            j = rng.integers(0, i)
            d = RCOV[Z[els[i]]] + RCOV[Z[els[j]]]
            u = rng.normal(size=3)
            p = X[j] + d * (0.95 + 0.15 * rng.random()) * u / np.linalg.norm(u)
            if all(np.linalg.norm(p - X[k]) > 0.8 * (RCOV[Z[els[i]]] + RCOV[Z[els[k]]]) for k in range(i) if k != j):
                X.append(p)
                break
        else:
            X.append(X[-1] + np.array([2.5, 0, 0]))
    return els, np.array(X)


def place_fragments(frags, gap=3.0):
    """Ions of a salt side by side along x, separated by gap Angstrom between their surfaces."""
    els, X, x0 = [], [], 0.0
    for e, P in frags:
        P = P - P.mean(0)
        P[:, 0] += x0 - P[:, 0].min()
        x0 = P[:, 0].max() + gap
        els += list(e)
        X += list(P)
    return els, np.array(X)


def rubredoxin_cut(n_atoms, pdb):
    lines = [l for l in open(pdb) if l.startswith(("ATOM", "HETATM"))]
    els = [l[76:78].strip().capitalize() for l in lines]
    X = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    keep = [i for i, e in enumerate(els) if e in ("C", "H", "N", "O", "S") and lines[i][17:20] != "HOH"]
    c = X[keep].mean(0)
    order = sorted(keep, key=lambda i: np.linalg.norm(X[i] - c))[:n_atoms]
    return [els[i] for i in order], X[order]


# ---------------------------------------------------------------- the case list
SEED_SET = REPO / "tests" / "nbo_reference_v2" / "data"
ORGANICS = ["C", "CC", "C=C", "C#C", "CO", "CN", "C=O", "OC=O", "CC(=O)O", "c1ccccc1", "c1ccncc1", "c1ccsc1", "C1CC1",
            "C1C2C1C2", "C12C3C4C1C5C2C3C45", "OCC(O)CO", "NCC(=O)O", "CC(N)C(=O)O", "c1ccc2ccccc2c1", "CS(=O)C",
            "OP(=O)(O)O", "FC(F)(F)C(F)(F)F", "ClC(Cl)Cl", "BrC(Br)(Br)Br", "C[Si](C)(C)C", "OB(O)O", "N#Cc1ccccc1",
            "O=C1NC(=O)C=C1", "CCCCCCCC", "OC1C(O)C(O)C(O)C(O)C1O", "c1ccc(cc1)c1ccccc1", "CC(C)(C)c1ccc(O)cc1",
            "[NH4+]", "[OH3+]", "NC(N)=[NH2+]", "CC(=O)[O-]", "[O-]C(=O)[O-]", "[O-]S(=O)(=O)[O-]", "[O-][N+](=O)[O-]",
            "OP(=O)([O-])[O-]", "[F-]", "[OH-]", "C[N+](C)(C)C", "[GeH4]", "[AsH3]", "[SeH2]", "[SiH4]", "PC(P)P",
            "[Li]F", "[Na]Cl", "[K]Br", "FS(F)(F)(F)F", "ClF", "CC#N"]
LARGE_SMILES = ["CC(=O)N" + "CC(=O)N" * 5 + "C", "C" * 20, "OC(=O)" + "C" * 18 + "C", "CC(=O)N" + "C(C)C(=O)N" * 8 + "C",
                "C" * 40, "CC(=O)N" + "C(C)C(=O)N" * 13 + "C", "C" * 48]


def gen_cases(seed, full=True):
    rng = np.random.default_rng(seed)
    cases = []

    def add(stratum, name, els, X, charge=0, mult=None, basis="def2-svp", method=None, tags=()):
        nel = sum(Z[e] for e in els) - charge
        if mult is None:
            mult = 1 if nel % 2 == 0 else 2
        cases.append(dict(stratum=stratum, name=name, elements=list(els), coords=np.asarray(X, float).tolist(),
                          charge=int(charge), mult=int(mult), basis=basis, method=method, tags=list(tags)))

    for d in sorted(SEED_SET.iterdir()):
        if not d.is_dir():
            continue
        inp = next(d.glob("*.inp")).read_text()
        q, m = map(int, re.search(r"^\*\s*xyz\s+(-?\d+)\s+(\d+)", inp, re.M).groups())
        L = (d / (d.name + ".xyz")).read_text().split("\n")
        n = int(L[0])
        at = [l.split() for l in L[2:2 + n]]
        st = "3d" if any(Z[a[0]] in range(21, 31) for a in at) else "main"
        add(st, "seed_" + d.name, [a[0] for a in at], [[float(v) for v in a[1:4]] for a in at], q, m)
    for i, s in enumerate(ORGANICS):
        els, X, q = from_rdkit(s, seed + i)
        add("ions" if q else "main", "org_%02d" % i, els, X, q)
    for i, s in enumerate(LARGE_SMILES):
        els, X, q = from_rdkit(s, seed + 100 + i)
        add("large", "large_%02d" % i, els, X, q, tags=("large",))
    pool = ["H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Li", "Na", "Mg", "Al", "K", "Ca", "Ga", "Ge", "As", "Se", "Br"]
    w = np.array([10, 1, 8, 4, 4, 2, 1, 1, 1, 1.5, .5, .5, .5, .5, .3, .3, .3, .3, .3, .3, .5])
    for i in range(36 if full else 4):
        n = int(rng.integers(3, 15))
        els, X = mindless(rng, n, pool, w / w.sum())
        q = int(rng.choice([0, 0, 0, 1, -1]))
        nel = sum(Z[e] for e in els) - q
        m = 1 if nel % 2 == 0 else 2
        if nel % 2 == 0 and rng.random() < 0.2:
            m = 3
        add("mindless", "mindless_%02d" % i, els, X, q, m)
    tm = [("Sc", "oct", "OH2", 2.15, 3, 1), ("Ti", "tet", "Cl", 2.17, 0, 1), ("V", "oct", "OH2", 2.12, 3, 3),
          ("Cr", "oct", "CO", 1.92, 0, 1), ("Mn", "oct", "OH2", 2.18, 2, 6), ("Fe", "oct", "OH2", 2.0, 3, 6),
          ("Fe", "oct", "CN", 1.95, -4, 1), ("Co", "oct", "NH3", 1.97, 3, 1), ("Co", "tet", "Cl", 2.27, -2, 4),
          ("Ni", "oct", "NH3", 2.12, 2, 3), ("Ni", "sqp", "CN", 1.86, -2, 1), ("Cu", "tet", "Cl", 2.23, -2, 2),
          ("Cu", "lin", "Cl", 2.10, -1, 1), ("Zn", "tet", "OH2", 2.0, 2, 1), ("Zn", "tet", "Cl", 2.27, -2, 1),
          ("Fe", "tet", "Cl", 2.19, -1, 6), ("Mn", "tet", "O", 1.63, -1, 1), ("Cr", "oct", "F", 1.93, -3, 4)]
    for i, (M, g, L, d, q, m) in enumerate(tm):
        els, X = complex_(M, g, L, d)
        if L == "O":
            q = -1
        add("3d", "tm3d_%02d_%s%s" % (i, M, L), els, X, q, m)
    for M, mult in (("Fe", 1), ("Co", 2), ("Ni", 3)):
        els, X = metallocene(M)
        add("3d", "cp2" + M, els, X, 0, mult)
    heavy = [("Pd", "sqp", "Cl", 2.31, -2, 1), ("Pt", "sqp", "Cl", 2.31, -2, 1), ("Ag", "lin", "NH3", 2.12, 1, 1),
             ("Au", "lin", "Cl", 2.26, -1, 1), ("Mo", "oct", "CO", 2.06, 0, 1), ("W", "oct", "CO", 2.06, 0, 1),
             ("Hg", "lin", "I", 2.55, 0, 1), ("Sn", "tet", "Cl", 2.28, 0, 1), ("Xe", "sqp", "F", 1.95, 0, 1),
             ("Te", "oct", "F", 1.82, 0, 1), ("Ru", "oct", "NH3", 2.14, 3, 2), ("Rh", "oct", "Cl", 2.35, -3, 1),
             ("I", "lin", "I", 2.92, -1, 1), ("Pb", "tet", "Cl", 2.38, 0, 1), ("Bi", "tri", "Cl", 2.48, 0, 1),
             ("Os", "tet", "O", 1.71, 0, 1), ("Cd", "tet", "Cl", 2.45, -2, 1), ("Zr", "tet", "Cl", 2.32, 0, 1),
             ("Ir", "oct", "Cl", 2.35, -2, 2), ("Re", "tet", "O", 1.72, -1, 1)]
    for i, (M, g, L, d, q, m) in enumerate(heavy):
        els, X = complex_(M, g, L, d)
        add("4d5d_ecp", "hv_%02d_%s%s" % (i, M, L), els, X, q, m, basis="def2-svp", tags=("ecp",))
    els, X = metallocene("Ru", 1.82)
    add("4d5d_ecp", "cp2Ru", els, X, 0, 1, tags=("ecp",))
    for name, (els, X), q in (("CsI", (["Cs", "I"], [[0, 0, 0], [3.32, 0, 0]]), 0), ("RbBr", (["Rb", "Br"], [[0, 0, 0], [2.94, 0, 0]]), 0),
                              ("BaO", (["Ba", "O"], [[0, 0, 0], [1.94, 0, 0]]), 0), ("SrCl2", (["Sr", "Cl", "Cl"], [[0, 0, 0], [2.6, 0, 0], [-2.6, 0, 0]]), 0)):
        add("4d5d_ecp", "salt_" + name, els, X, q, tags=("ecp",))
    for i, (M, g, L, d, q, m) in enumerate([("Ag", "lin", "Cl", 2.3, -1, 1), ("I", "lin", "Cl", 2.55, -1, 1),
                                           ("Pd", "sqp", "Cl", 2.31, -2, 1), ("Sn", "tet", "Cl", 2.28, 0, 1),
                                           ("Pt", "sqp", "Cl", 2.31, -2, 1), ("Hg", "lin", "Cl", 2.3, 0, 1),
                                           ("Xe", "sqp", "F", 1.95, 0, 1)]):
        els, X = complex_(M, g, L, d)
        add("4d5d_ae", "ae_%02d_%s%s" % (i, M, L), els, X, q, m, basis="sto-3g" if Z[M] <= 54 else "mini", tags=("ae_heavy",))
    for M, g, L, d, q, m in (("La", "tri", "Cl", 2.62, 0, 1), ("Ce", "tet", "Cl", 2.52, 0, 1), ("Gd", "tri", "Cl", 2.49, 0, 8),
                             ("Lu", "tri", "Cl", 2.39, 0, 1), ("Eu", "tri", "Cl", 2.55, 0, 7), ("Yb", "tri", "Cl", 2.40, 0, 2)):
        els, X = complex_(M, g, L, d)
        add("4f5f", "ln_%s" % M, els, X, q, m, tags=("ecp",))
    els, X = complex_("U", "oct", "F", 2.0)
    add("4f5f", "an_UF6", els, X, 0, 1, tags=("ecp",))
    salts = [("NH4Cl", [("[NH4+]", 1), ("[Cl-]", -1)]), ("NaBF4", [("[Na+]", 1), ("F[B-](F)(F)F", -1)]),
             ("guanidinium_nitrate", [("NC(N)=[NH2+]", 1), ("[O-][N+](=O)[O-]", -1)]),
             ("K2SO4", [("[K+]", 1), ("[O-]S(=O)(=O)[O-]", -2), ("[K+]", 1)]),
             ("MgCl2", [("[Cl-]", -1), ("[Mg+2]", 2), ("[Cl-]", -1)])]
    for name, parts in salts:
        frags = []
        for s, q in parts:
            e, X, _ = from_rdkit(s, seed)
            frags.append((e, X))
        els, X = place_fragments(frags)
        add("salts", "salt_" + name, els, X, 0, 1)
    e1, X1 = complex_("Co", "oct", "NH3", 1.97)
    frags = [(e1, X1)] + [(["Cl"], np.zeros((1, 3)))] * 3
    els, X = place_fragments(frags)
    add("salts", "salt_CoNH36Cl3", els, X, 0, 1)
    for i, (b, smi) in enumerate([("def2-tzvp", "O"), ("def2-tzvp", "C=O"), ("def2-svpd", "[OH-]"), ("def2-svpd", "CC(=O)[O-]"),
                                  ("def2-tzvp", "FS(F)(F)(F)(F)F"), ("cc-pv5z", "O"), ("cc-pv6z", "[H][H]"), ("def2-qzvp", "N#N"),
                                  ("def2-tzvp", "Cl[Cu-]Cl"), ("sto-3g", "c1ccccc1"), ("sto-3g", "CCCCCCO"), ("3-21g", "OCC(=O)O")]):
        els, X, q = from_rdkit(smi, seed + 200 + i)
        add("basis", "basis_%02d_%s" % (i, b), els, X, q, basis=b, tags=("highl",) if b in ("cc-pv5z", "cc-pv6z", "def2-qzvp") else ())
    pdb = REPO / "tests" / "chemspace" / "1yk4.pdb"
    if pdb.exists():
        for n in (300, 400, 500):
            els, X = rubredoxin_cut(n, pdb)
            nel = sum(Z[e] for e in els)
            add("scaling", "rubredoxin_%d" % n, els, X, nel % 2, 1, basis="sto-3g", method="hf", tags=("scaling",))
    methods = ["hf", "pbe", "pbe0", "r2scan"]
    for i, c in enumerate(cases):
        if c["method"] is None:
            c["method"] = methods[int(rng.integers(0, 4))] if c["stratum"] != "scaling" else "hf"
        c["partition"] = PARTS[i % 4]
        c["id"] = "%03d_%s" % (i, c["name"])
    # metamorphic, determinism and pyscf subsets: spread over the strata, drawn with the same generator
    by = {}
    for c in cases:
        by.setdefault(c["stratum"], []).append(c)
    for st, cs in by.items():
        small = [c for c in cs if len(c["elements"]) <= 30]
        for c in rng.permutation(len(small))[:4]:
            small[c]["tags"].append("meta")
        for c in rng.permutation(len(small))[:2]:
            small[c]["tags"].append("pyscf")
    if not full:
        # one small case per stratum, the partitions in turn so all five are covered; run at -acc 3, where every partition
        # holds 1e-3 e (at -acc 2 root causes B and C break it)
        pick, seen = [], set()
        for c in cases:
            if c["stratum"] in seen or c["stratum"] in ("large", "scaling") or len(c["elements"]) > 12 or "highl" in c["tags"]:
                continue
            n = nbf_of(c["elements"], c["basis"])
            if n is None or n > 150 or c["name"].startswith("ae_06"):
                continue
            seen.add(c["stratum"])
            pick.append(c)
        for c in [c for c in cases if c["name"] in ("seed_water", "tm3d_13_ZnOH2", "hv_06_HgI")]:
            pick.append(c)
        k = 0
        for c in pick:
            # the sharp partitions need -acc 4 on the heavy atoms (root cause B), so those keep Hirshfeld
            heavy = c["stratum"] in ("4d5d_ecp", "4d5d_ae", "4f5f")
            c["partition"] = "hirshfeld" if heavy else PARTS[k % 4]
            k += 0 if heavy else 1
            c["tags"] = [t for t in c["tags"] if t not in ("meta", "pyscf")]
        cases = pick
    return cases


# ---------------------------------------------------------------- writers
def box_of(X, margin=10.0, cubic=False):
    L = X.max(0) - X.min(0) + 2 * margin
    if cubic:
        L[:] = L.max()
    return L


def write_xyz(p, els, X):
    p.write_text("%d\n\n" % len(els) + "".join("%s %.8f %.8f %.8f\n" % (e, *x) for e, x in zip(els, X)))


def write_toml(p, xyz, c, threads, df=True, extra=""):
    s = "threads = %d\n\n[scf]\ninput = \"%s\"\nmethod = \"%s\"\nbasis = \"%s\"\ncharge = %d\nmultiplicity = %d\n" \
        "spherical = true\noutput = \"fchk\"\n" % (threads, xyz, c["method"], c["basis"], c["charge"], c["mult"])
    if df:
        s += "df-basis = \"def2-universal-jkfit\"\n"
    if c["method"] != "hf":
        s += DFT_GRID
    p.write_text(s + extra)


def write_cif(p, els, frac, L, labels, ops=("x,y,z",), sg="P 1"):
    o = ["data_chemspace", "_space_group_name_H-M_alt '%s'" % sg, "loop_", "_space_group_symop_operation_xyz"] + list(ops)
    o += ["_cell_length_%s %.6f" % (k, v) for k, v in zip("abc", L)]
    o += ["_cell_angle_alpha 90", "_cell_angle_beta 90", "_cell_angle_gamma 90", "_diffrn_radiation_wavelength 0.71073",
          "loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y",
          "_atom_site_fract_z", "_atom_site_U_iso_or_equiv", "_atom_site_adp_type", "_atom_site_occupancy"]
    o += ["%s %s %.8f %.8f %.8f 0.02 Uiso 1" % (l, e, *f) for l, e, f in zip(labels, els, frac)]
    p.write_text("\n".join(o) + "\n")


def write_hkl(p, hkls):
    p.write_text("".join("%4d%4d%4d%8.2f%8.2f\n" % (h, k, l, 100.0, 1.0) for h, k, l in hkls) + "   0   0   0    0.00    0.00\n")


def low_hkl(L, dmin):
    """Every reflection with d >= dmin of an orthogonal cell (both Friedel mates)."""
    out = []
    n = [int(math.floor(Li / dmin)) for Li in L]
    for h in range(-n[0], n[0] + 1):
        for k in range(-n[1], n[1] + 1):
            for l in range(-n[2], n[2] + 1):
                if (h, k, l) != (0, 0, 0) and (h / L[0]) ** 2 + (k / L[1]) ** 2 + (l / L[2]) ** 2 <= 1 / dmin ** 2:
                    out.append((h, k, l))
    for i in range(3):
        for m in range(1, 7):
            v = [0, 0, 0]
            v[i] = m
            if tuple(v) not in out:
                out.append(tuple(v))
    return out


def setup_case(c, d, cpus):
    d.mkdir(parents=True, exist_ok=True)
    els, X = c["elements"], np.array(c["coords"])
    X = X - X.mean(0)
    cubic = "meta" in c["tags"]
    L = box_of(X, cubic=cubic)
    X = X + L / 2
    labels = ["%s%d" % (e, i + 1) for i, e in enumerate(els)]
    write_xyz(d / "mol.xyz", els, X)
    write_cif(d / "mol.cif", els, X / L, L, labels)
    write_toml(d / "mol.toml", "mol.xyz", c, cpus)
    write_hkl(d / "low.hkl", low_hkl(L, 2.5))
    meta = dict(c, box=L.tolist(), labels=labels)
    meta["nbf"] = nbf_of(els, c["basis"])
    meta["n_core"] = sum(ecp_core(e, c["basis"]) for e in els)
    meta["nel"] = sum(Z[e] for e in els) - c["charge"]
    meta["ecp_mode"] = 1 if meta["n_core"] else 0
    meta["size_class"] = size_class(len(els))
    (d / "case.json").write_text(json.dumps(meta, indent=1))
    return meta


def cmd_generate(a):
    out = pathlib.Path(a.out)
    pdb = REPO / "tests" / "chemspace" / "1yk4.pdb"
    if a.set == "full" and not pdb.exists():
        try:
            subprocess.run(["curl", "-s", "-m", "60", "-o", str(pdb), "https://files.rcsb.org/download/1YK4.pdb"], check=True)
        except Exception as e:
            print("no rubredoxin scaling cases:", e)
    cases = gen_cases(a.seed, a.set == "full")
    for c in cases:
        setup_case(c, out / c["id"], a.cpus)
    print(len(cases), "cases in", out)


# ---------------------------------------------------------------- running and parsing
def run(exe, args, cwd, timeout, env_extra=None):
    env = dict(os.environ, OMP_WAIT_POLICY="PASSIVE")
    if env_extra:
        env.update(env_extra)
    t0 = time.perf_counter()
    try:
        p = subprocess.run([str(exe)] + args + ["-no_gpu"], cwd=cwd, capture_output=True, text=True, timeout=timeout, env=env)
        rc, out = p.returncode, p.stdout + p.stderr
    except subprocess.TimeoutExpired:
        rc, out = "timeout", ""
    wall = time.perf_counter() - t0
    log = (pathlib.Path(cwd) / "NoSpherA2.log")
    text = log.read_text(errors="replace") if log.exists() else ""
    return dict(rc=rc, wall=wall, log=text, out=out)


ERR_PAT = re.compile(r"(Error in |[Ee]xception|terminate called|what\(\)|Segmentation fault|Aborted)")


def first_error(r):
    for l in (r["log"] + "\n" + r["out"]).split("\n"):
        if ERR_PAT.search(l):
            i = (r["log"] + "\n" + r["out"]).split("\n").index(l)
            nxt = (r["log"] + "\n" + r["out"]).split("\n")[i:i + 3]
            return " | ".join(s.strip() for s in nxt if s.strip())[:300]
    return ""


def read_tscb(p):
    b = pathlib.Path(p).read_bytes()
    o = 0
    hs = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
    header = b[o:o + hs].decode(errors="replace"); o += hs
    cnt = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
    if "SCATTERER_IDS" in header:
        ids = [b[o + 16 * i:o + 16 * (i + 1)].hex() for i in range(cnt)]; o += 16 * cnt
    else:
        ids = b[o:o + cnt].decode().split(); o += cnt
    nr = int(np.frombuffer(b, np.int32, 1, o)[0]); o += 4
    rec = (len(b) - o) // max(nr, 1)
    isz = (rec - 16 * len(ids)) // 3
    dt = np.dtype([("h", np.int32 if isz == 4 else np.int64, 3), ("f", np.complex128, len(ids))])
    arr = np.frombuffer(b, dt, nr, o)
    return ids, arr["h"].copy(), arr["f"].copy()


def parse_breakdown(log):
    st = {}
    for m in re.finditer(r"\.\.\. for (.+?)\s*:\s*(\d+):(\d+):(\d+)", log):
        st[m.group(1).strip()] = int(m.group(2)) * 60 + int(m.group(3)) + int(m.group(4)) / 1000.0
    m = re.search(r"Total Time\s*:\s*(\d+):(\d+):(\d+)", log)
    if m:
        st["total"] = int(m.group(1)) * 60 + int(m.group(2)) + int(m.group(3)) / 1000.0
    return st


STAGE_MAP = {"grid": ["Prototype Grid setup", "Atomic Grid setup", "Grid Pruning"],
             "weights": ["Hirshfeld Weights", "Becke Weights", "TFVC Weights", "MBIS Weights", "EMBIS Weights", "Weights"],
             "density": ["WFN evaluation on grid", "combined density vectors", "calculate charges"],
             "ft_tsc": ["Fourier transform", "tsc calculation"], "setup": ["cif reading", "k-points preparation"]}


def stages(r):
    b = parse_breakdown(r["log"])
    s = {k: 0.0 for k in STAGE_MAP}
    for k, names in STAGE_MAP.items():
        for n in b:
            if n in names or (k == "weights" and n.endswith("Weights")):
                s[k] += b[n]
    s["total_breakdown"] = b.get("total", 0.0)
    return s


def electron_count(log):
    m = re.findall(r"^\s*(Becke|Hirshfeld|TVFC|TFVC|MBIS|EMBIS):\s+([-\d.eE+naif]+)", log, re.M)
    return float(m[-1][1]) if m else None


def charge_table(log):
    i = log.rfind("Table of Charges in electrons")
    if i < 0:
        return None
    rows = []
    for l in log[i:].split("\n")[2:]:
        t = l.split()
        if len(t) < 2 or t[0].startswith("Total"):
            break
        try:
            rows.append((t[0], float(t[1])))
        except ValueError:
            break
    return rows


def valence_count(log, meta):
    """The log's electron total carries each ECP atom's core (GridManager adds it); the valence density is the rest."""
    n = electron_count(log)
    return None if n is None else n - meta["n_core"]


def check_charges(R, log, meta, res, p="hirshfeld"):
    """Charges are printed to 1e-3, so their sum carries up to 5e-4 per atom of rounding."""
    ct = charge_table(log)
    if not ct:
        return
    s = sum(q for _, q in ct)
    res["info"]["charge_sum_" + p] = s
    R.check("4_charge_sum", abs(s - meta["charge"]) <= 1e-3 + 5e-4 * len(ct), "%.4f (%d rows)" % (s, len(ct)), meta["charge"], partition=p)
    if len(ct) != len(meta["elements"]):
        R.check("4_missing_rows", False, "%d charge rows" % len(ct), "%d atoms" % len(meta["elements"]), partition=p)


def grid_points(log):
    m = re.findall(r"Total grid points: (\d+)|Generated total of (\d+) grid points", log)
    return int(m[-1][0] or m[-1][1]) if m else None


def scf_energy(fchk):
    try:
        t = pathlib.Path(fchk).read_text()
        return float(re.search(r"(?:SCF|Total) Energy\s+R\s+(\S+)", t).group(1))
    except Exception:
        return None


def occ_scf_time(d):
    # shortcut: DUSK's SCF log (NoSpherA2_OCC.log) carries no timing, so the scf column stays empty until it does
    return None


def f000(ids, H, F, L):
    """Sum over atoms of f(0): the six lowest orders along a*, b*, c*, a degree-5 polynomial in s^2 at s = 0. Three
    orders leave 2e-3 e of extrapolation error on heavy atoms; six agree with the integrated count to 1e-6."""
    idx = {tuple(h): i for i, h in enumerate(H)}
    est = []
    for ax in range(3):
        xs, ys = [], []
        for m in range(1, 7):
            v = [0, 0, 0]
            v[ax] = m
            if tuple(v) in idx:
                xs.append((m / (2 * L[ax])) ** 2)
                ys.append(F[idx[tuple(v)]].real.sum())
        if len(xs) == 6:
            est.append(float(np.polyval(np.polyfit(xs, ys, 5), 0.0)))
    return float(np.mean(est)) if est else None


def shift_fchk(src, dst, t_bohr):
    lines = pathlib.Path(src).read_text().split("\n")
    out, i = [], 0
    while i < len(lines):
        l = lines[i]
        out.append(l)
        if l.startswith("Current cartesian coordinates"):
            n = int(l.split()[-1])
            vals = []
            i += 1
            while len(vals) < n:
                vals += [float(v) for v in lines[i].split()]
                i += 1
            v = np.array(vals).reshape(-1, 3) + t_bohr
            flat = v.ravel()
            for k in range(0, len(flat), 5):
                out.append("".join("%16.8E" % x for x in flat[k:k + 5]))
            continue
        i += 1
    pathlib.Path(dst).write_text("\n".join(out))


class Recorder:
    def __init__(self, meta):
        self.meta, self.fail, self.info = meta, [], {}

    def check(self, oracle, ok, measured="", expected="", err="", partition=None):
        if not ok:
            self.fail.append(dict(oracle=oracle, measured=str(measured), expected=str(expected), error=err,
                                  partition=partition or "hirshfeld"))
        return ok


def tsc_args(meta, extra):
    a = ["-cif", "mol.cif"] + extra
    if meta["ecp_mode"]:
        a += ["-ECP", "1"]
    return a


def table_ok(R, r, name, partition="hirshfeld", d=None):
    R.check("1_exit", r["rc"] == 0, r["rc"], 0, first_error(r), partition)
    e = first_error(r) if r["rc"] == 0 else ""
    if e:
        R.check("1_exception_text", False, e[:80], "none", e, partition)
    p = pathlib.Path(d) / "experimental.tscb"
    if r["rc"] != 0 or not p.exists():
        return None
    ids, H, F = read_tscb(p)
    shutil.move(str(p), str(pathlib.Path(d) / (name + ".tscb")))
    bad = int((~np.isfinite(F)).sum())
    R.check("2_nan_inf", bad == 0, "%d non-finite" % bad, 0, "", partition)
    return ids, H, F


def case_run(d, exe, cpus, checks):
    d = pathlib.Path(d)
    meta = json.loads((d / "case.json").read_text())
    R = Recorder(meta)
    res = dict(id=meta["id"], timing={}, info={})
    if meta["nbf"] is None:
        res["skipped"] = "no %s basis for %s in DUSK" % (meta["basis"], sorted(set(meta["elements"])))
        return res, R
    budget = SCALING_NBF_BUDGET if meta["stratum"] == "scaling" else NBF_BUDGET
    if meta["nbf"] > budget:
        res["skipped"] = "nbf %d over budget %d" % (meta["nbf"], budget)
        return res, R
    write_toml(d / "mol.toml", "mol.xyz", meta, cpus)
    nval = meta["nel"] - meta["n_core"]
    # production: SCF + Hirshfeld tsc at -dmin 0.8, -acc 2, all threads
    # the rubredoxin cut-outs are there for the scaling of SCF, grid and partition; at 0.8 A their tables would be 2-4 GB
    dmin = "2.0" if meta["stratum"] == "scaling" else "0.8"
    r = run(exe, ["-occ", "mol.toml"] + tsc_args(meta, ["-dmin", dmin, "-acc", "2", "-cpus", str(cpus)]), d, WALL_CAP)
    res["prod"] = dict(rc=r["rc"], wall=r["wall"], stages=stages(r), scf=occ_scf_time(d), grid=grid_points(r["log"]))
    tab = table_ok(R, r, "prod", d=d)
    fchk = d / "mol.owf.fchk"
    if tab is None or not fchk.exists():
        res["error"] = first_error(r)
        return res, R
    ids, H, F = tab
    res["prod"]["nrefl"] = len(H)
    ne = valence_count(r["log"], meta)
    res["info"]["ne_acc2"] = ne
    R.check("3_electron_count", ne is not None and abs(ne - nval) <= 1e-3, ne, nval)
    check_charges(R, r["log"], meta, res)
    f0 = f000(ids, H, F, meta["box"])
    if f0 is not None and ne is not None:
        res["info"]["F000"] = f0
        exp = ne + meta["n_core"]
        R.check("4_F000", abs(f0 - exp) <= 1e-3, "%.5f" % f0, "%.5f (integrated valence + ECP core)" % exp)
    E = scf_energy(fchk)
    res["info"]["E"] = E
    R.check("2_nan_energy", E is not None and math.isfinite(E), E, "finite")
    if "acc" in checks:
        errs = {}
        for acc in (1, 3):
            r2 = run(exe, ["-wfn", "mol.owf.fchk"] + tsc_args(meta, ["-hkl", "low.hkl", "-acc", str(acc), "-cpus", str(cpus)]), d, WALL_CAP)
            table_ok(R, r2, "acc%d" % acc, d=d)
            n2 = valence_count(r2["log"], meta)
            errs[acc] = None if n2 is None else abs(n2 - nval)
        errs[2] = abs(ne - nval)
        res["info"]["ne_err_by_acc"] = errs
        if errs[1] is not None and errs[3] is not None:
            R.check("3_electron_count_converges", errs[3] <= max(errs[1], 1e-4) and errs[3] <= 1e-3,
                    "acc1 %.2e acc2 %.2e acc3 %.2e" % (errs[1], errs[2], errs[3]), "acc3 <= acc1 and <= 1e-3")
    if "part" in checks:
        p = meta["partition"]
        r2 = run(exe, ["-wfn", "mol.owf.fchk"] + tsc_args(meta, ["-hkl", "low.hkl", "-acc", "2", "-cpus", str(cpus)] + PART_FLAG[p]), d, WALL_CAP)
        res["part"] = dict(name=p, wall=r2["wall"], stages=stages(r2))
        t2 = table_ok(R, r2, "part_" + p, p, d)
        if t2:
            n2 = valence_count(r2["log"], meta)
            res["info"]["ne_" + p] = n2
            R.check("3_electron_count", n2 is not None and abs(n2 - nval) <= 1e-3, n2, nval, partition=p)
            check_charges(R, r2["log"], meta, res, p)
    base = None
    if "det" in checks or "trans" in checks:
        r1 = run(exe, ["-wfn", "mol.owf.fchk"] + tsc_args(meta, ["-hkl", "low.hkl", "-acc", "2", "-cpus", str(cpus)]), d, WALL_CAP)
        base = table_ok(R, r1, "low_all", d=d)
    if "det" in checks and base:
        r1 = run(exe, ["-wfn", "mol.owf.fchk"] + tsc_args(meta, ["-hkl", "low.hkl", "-acc", "2", "-cpus", "1"]), d, WALL_CAP)
        one = table_ok(R, r1, "low_1", d=d)
        if one:
            dev = float(np.abs(one[2] - base[2]).max() / np.abs(base[2]).max())
            res["info"]["det_tsc_rel"] = dev
            R.check("6_determinism_tsc", dev <= 1e-12, "%.2e" % dev, "<= 1e-12 relative (cpus 1 vs %d)" % cpus)
    if "trans" in checks and base:
        t = np.array([0.731, -0.412, 0.293])
        X = np.array([[float(v) for v in l.split()[1:4]] for l in (d / "mol.xyz").read_text().split("\n")[2:] if l.strip()])
        L = np.array(meta["box"])
        write_cif(d / "trans.cif", meta["elements"], (X + t) / L, L, meta["labels"])
        shift_fchk(fchk, d / "trans.fchk", t / BOHR)
        a = ["-wfn", "trans.fchk", "-cif", "trans.cif", "-hkl", "low.hkl", "-acc", "2", "-cpus", str(cpus)] + (["-ECP", "1"] if meta["ecp_mode"] else [])
        r1 = run(exe, a, d, WALL_CAP)
        tr = table_ok(R, r1, "trans", d=d)
        if tr:
            dev = float(np.abs(tr[2] - base[2]).max() / np.abs(base[2]).max())
            res["info"]["trans_rel"] = dev
            R.check("5_translation", dev <= 1e-6, "%.2e" % dev, "<= 1e-6 relative")
    if "meta" in meta["tags"] and "scf" in checks:
        metamorphic_scf(d, exe, cpus, meta, R, res, base)
    return res, R


def rerun_scf(d, exe, cpus, meta, name, els, X, labels, L, hirsh_only=True):
    sub = d / name
    sub.mkdir(exist_ok=True)
    write_xyz(sub / "mol.xyz", els, X)
    write_cif(sub / "mol.cif", els, X / L, L, labels)
    c = dict(meta)
    c["method"] = "hf"
    write_toml(sub / "mol.toml", "mol.xyz", c, cpus)
    shutil.copy(d / "low.hkl", sub / "low.hkl")
    r = run(exe, ["-occ", "mol.toml"] + tsc_args(meta, ["-hkl", "low.hkl", "-acc", "2", "-cpus", str(cpus)]), sub, WALL_CAP)
    return r, sub


def metamorphic_scf(d, exe, cpus, meta, R, res, base):
    els = meta["elements"]
    X = np.array([[float(v) for v in l.split()[1:4]] for l in (d / "mol.xyz").read_text().split("\n")[2:] if l.strip()])
    L = np.array(meta["box"])
    cen = L / 2
    ref, sub = rerun_scf(d, exe, cpus, meta, "m_ref", els, X, meta["labels"], L)
    tref = table_ok(R, ref, "m_ref", d=sub)
    if not tref:
        return
    E_ref = scf_energy(sub / "mol.owf.fchk")
    q_ref = charge_table(ref["log"])
    idx_ref = {tuple(h): i for i, h in enumerate(tref[1])}
    # 90 degree rotation about z: (x, y, z) -> (-y, x, z); f'(R h) = f(h)
    Rz = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], float)
    r, s = rerun_scf(d, exe, cpus, meta, "m_rot90", els, (X - cen) @ Rz.T + cen, meta["labels"], L)
    t = table_ok(R, r, "m_rot90", d=s)
    if t:
        devs = []
        for i, h in enumerate(t[1]):
            j = idx_ref.get(tuple(int(v) for v in np.rint(np.linalg.solve(Rz, h))))
            if j is not None:
                devs.append(np.abs(t[2][i] - tref[2][j]).max())
        dev = float(max(devs) / np.abs(tref[2]).max()) if devs else float("nan")
        res["info"]["rot90_rel"] = dev
        R.check("5_lattice_rotation", dev <= 1e-4, "%.2e" % dev, "<= 1e-4 relative (HF re-run, hkl mapped by R)")
    Rg = rotation(np.random.default_rng(7))
    r, s = rerun_scf(d, exe, cpus, meta, "m_rotgen", els, (X - cen) @ Rg.T + cen, meta["labels"], L)
    if table_ok(R, r, "m_rotgen", d=s):
        q = charge_table(r["log"])
        dq = max(abs(a[1] - b[1]) for a, b in zip(q, q_ref)) if q and q_ref else float("nan")
        res["info"]["rotgen_dq"] = dq
        E = scf_energy(s / "mol.owf.fchk")
        R.check("5_general_rotation_charges", dq <= 2e-3, "%.2e" % dq, "<= 2e-3 e")
        if E is not None and E_ref is not None:
            R.check("5_general_rotation_energy", abs(E - E_ref) <= 1e-7, "%.2e" % abs(E - E_ref), "<= 1e-7 Eh")
    perm = list(np.random.default_rng(11).permutation(len(els)))
    r, s = rerun_scf(d, exe, cpus, meta, "m_perm", [els[i] for i in perm], X[perm], [meta["labels"][i] for i in perm], L)
    t = table_ok(R, r, "m_perm", d=s)
    if t:
        col = {k: i for i, k in enumerate(tref[0])}
        miss = [k for k in t[0] if k not in col]
        if miss or len(t[1]) != len(tref[1]):
            R.check("5_permutation", False, "%d ids unmatched" % len(miss), "same ids")
        else:
            dev = max(float(np.abs(t[2][:, i] - tref[2][:, col[k]]).max()) for i, k in enumerate(t[0])) / np.abs(tref[2]).max()
            res["info"]["perm_rel"] = dev
            R.check("5_permutation", dev <= 1e-6, "%.2e" % dev, "<= 1e-6 relative")
    r, s = rerun_scf(d, exe, 1, meta, "m_threads1", els, X, meta["labels"], L)
    if table_ok(R, r, "m_threads1", d=s):
        E1 = scf_energy(s / "mol.owf.fchk")
        if E1 is not None and E_ref is not None:
            res["info"]["det_scf"] = abs(E1 - E_ref)
            R.check("6_determinism_scf", abs(E1 - E_ref) <= 1e-9, "%.2e" % abs(E1 - E_ref), "<= 1e-9 Eh (threads 1 vs %d)" % cpus)


def cmd_run(a):
    root = pathlib.Path(a.dir)
    exe = pathlib.Path(a.exe).resolve()
    checks = set(a.checks.split(","))
    dirs = sorted(p for p in root.iterdir() if (p / "case.json").exists())
    if a.only:
        dirs = [p for p in dirs if re.search(a.only, p.name)]
    out = root / ("results_%s.jsonl" % a.tag)
    done = set()
    if out.exists() and not a.redo:
        done = {json.loads(l)["id"] for l in out.read_text().split("\n") if l.strip()}
    from concurrent.futures import ThreadPoolExecutor

    def one(d):
        if d.name in done:
            return None
        t0 = time.perf_counter()
        try:
            res, R = case_run(d, exe, a.cpus, checks)
        except Exception as e:
            res, R = dict(id=d.name, info={}, error="harness: %r" % e), Recorder(json.loads((d / "case.json").read_text()))
            R.check("harness", False, repr(e)[:200], "")
        res["fail"] = R.fail
        res["case_wall"] = time.perf_counter() - t0
        with open(out, "a") as f:
            f.write(json.dumps(res) + "\n")
        print("%-40s %6.1f s %s" % (d.name, res["case_wall"], "SKIP " + res["skipped"] if "skipped" in res else
                                    ("ok" if not R.fail else "FAIL " + ",".join(sorted({x["oracle"] for x in R.fail})))), flush=True)
        return res

    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(one, dirs))


# ---------------------------------------------------------------- PySCF cross-checks (oracles 7, 8)
def read_rho(p):
    """-rho_at_points output: one density per line, in the order of the points."""
    return np.array([float(l.split()[-1]) for l in pathlib.Path(p).read_text().split("\n") if l.strip()])


def cmd_pyscf(a):
    import pyscf
    from pyscf import gto, scf, dft
    from pyscf.tools import molden
    root = pathlib.Path(a.dir)
    exe = pathlib.Path(a.exe).resolve()
    rows = []
    for d in sorted(p for p in root.iterdir() if (p / "case.json").exists()):
        meta = json.loads((d / "case.json").read_text())
        if "pyscf" not in meta["tags"] or meta["nbf"] is None or meta["nbf"] > 400 or meta["basis"] == "mini" or meta["id"] in a.skip.split(","):
            continue
        sub = d / "pyscf"
        sub.mkdir(exist_ok=True)
        els = meta["elements"]
        X = np.array([[float(v) for v in l.split()[1:4]] for l in (d / "mol.xyz").read_text().split("\n")[2:] if l.strip()])
        c = dict(meta, method="hf")
        write_xyz(sub / "mol.xyz", els, X)
        write_toml(sub / "mol.toml", "mol.xyz", c, a.cpus, df=False)
        write_cif(sub / "mol.cif", els, X / np.array(meta["box"]), meta["box"], meta["labels"])
        r = run(exe, ["-occ", "mol.toml", "-cif", "mol.cif", "-hkl", "../low.hkl", "-acc", "1"] + (["-ECP", "1"] if meta["ecp_mode"] else []), sub, WALL_CAP)
        E_occ = scf_energy(sub / "mol.owf.fchk")
        bas = meta["basis"]
        try:
            mol = gto.M(atom=[(e, tuple(x)) for e, x in zip(els, X)], basis=bas, ecp=bas if meta["n_core"] else None,
                        charge=meta["charge"], spin=meta["mult"] - 1, cart=False, verbose=0)
        except Exception as e:
            print(json.dumps(dict(id=meta["id"], note="PySCF has no %s for %s: %s" % (bas, sorted(set(els)), str(e)[:80]))), flush=True)
            continue
        mf = (scf.RHF(mol) if meta["mult"] == 1 else scf.UHF(mol))
        mf.conv_tol = 1e-10
        mf.max_cycle = 200
        E_py = mf.kernel()
        if not mf.converged:
            mf = mf.newton()
            E_py = mf.kernel()
        s2 = mf.spin_square()[0] if meta["mult"] > 1 else 0.0
        row = dict(id=meta["id"], stratum=meta["stratum"], basis=bas, mult=meta["mult"], E_occ=E_occ, E_pyscf=E_py,
                   dE=None if E_occ is None else E_occ - E_py, s2_pyscf=s2, s2_exact=(meta["mult"] ** 2 - 1) / 4.0)
        # DUSK's SCF log prints no <S^2>
        row["s2_occ"] = None
        molden.from_scf(mf, str(sub / "pyscf.molden"))
        rng = np.random.default_rng(5)
        pts = (X[rng.integers(0, len(els), 200)] + rng.normal(scale=0.6, size=(200, 3))) / BOHR
        (sub / "pts.txt").write_text("%d\n" % len(pts) + "".join("%.10f %.10f %.10f\n" % tuple(p) for p in pts))
        from pyscf.dft import numint
        ao = numint.eval_ao(mol, pts * 1.0)
        dm = mf.make_rdm1()
        rho_py = numint.eval_rho(mol, ao, dm if meta["mult"] == 1 else dm[0] + dm[1])
        rho = {}
        for tag, wf in (("molden", "pyscf.molden"), ("occ_fchk", "mol.owf.fchk")):
            rr = run(exe, ["-wfn", wf, "-rho_at_points", "pts.txt"], sub, 600)
            if (sub / "pts.txt.rho").exists():
                rho[tag] = read_rho(sub / "pts.txt.rho")
                (sub / "pts.txt.rho").rename(sub / ("rho_" + tag + ".txt"))
        rr = run(exe, ["-wfn", "pyscf.molden", "-gbw2wfn"], sub, 600)
        for tag, wf in (("wfn", "converted.wfn"), ("wfx", "converted.wfx")):
            if (sub / wf).exists():
                run(exe, ["-wfn", wf, "-rho_at_points", "pts.txt"], sub, 600)
                if (sub / "pts.txt.rho").exists():
                    rho[tag] = read_rho(sub / "pts.txt.rho")
                    (sub / "pts.txt.rho").rename(sub / ("rho_" + tag + ".txt"))
        sc = np.abs(rho_py).max()
        for tag, v in rho.items():
            row["rho_" + tag] = float(np.abs(v - rho_py).max() / sc) if len(v) == len(rho_py) else "length %d" % len(v)
        rows.append(row)
        print(json.dumps(row), flush=True)
    (root / "pyscf_crosscheck.json").write_text(json.dumps(rows, indent=1))


# ---------------------------------------------------------------- tables
def load_results(root, tag):
    p = root / ("results_%s.jsonl" % tag)
    out = {}
    if p.exists():
        for l in p.read_text().split("\n"):
            if l.strip():
                r = json.loads(l)
                out[r["id"]] = r
    return out


def cmd_tables(a):
    root = pathlib.Path(a.dir)
    res = load_results(root, a.tag)
    metas = {p.name: json.loads((p / "case.json").read_text()) for p in root.iterdir() if (p / "case.json").exists()}
    causes = json.loads(pathlib.Path(a.causes).read_text()) if a.causes and pathlib.Path(a.causes).exists() else []
    # oracle 1 second half: wall within 10x the median of the size class
    by_class = {}
    for k, r in res.items():
        if "prod" in r and r["prod"]["rc"] == 0:
            by_class.setdefault(metas[k]["size_class"], []).append(r["prod"]["wall"])
    med = {k: float(np.median(v)) for k, v in by_class.items()}
    rows = []
    for k, r in sorted(res.items()):
        m = metas[k]
        fails = list(r.get("fail", []))
        if "prod" in r and r["prod"]["rc"] == 0 and r["prod"]["wall"] > 10 * med[m["size_class"]] and m["size_class"] != "scaling":
            fails.append(dict(oracle="1_timeout_10x_median", measured="%.1f s" % r["prod"]["wall"],
                              expected="<= %.1f s" % (10 * med[m["size_class"]]), error="", partition="hirshfeld"))
        for f in fails:
            cause = "unclassified"
            for c in causes:
                if re.search(c["match_oracle"], f["oracle"]) and re.search(c.get("match_case", "."), k) and \
                        re.search(c.get("match_error", "."), f.get("error", "") + " " + f.get("measured", "")) and \
                        re.search(c.get("match_partition", "."), f.get("partition", "")):
                    cause = c["cause"]
                    break
            rows.append([cause, k, m["stratum"], " ".join(sorted(set(m["elements"]), key=lambda e: Z[e])),
                         "%d/%d" % (m["charge"], m["mult"]), m["method"], m["basis"], m["ecp_mode"], f.get("partition", ""),
                         f["oracle"], f["measured"], f["expected"], f.get("error", "").replace("\t", " ")[:200]])
    rows.sort(key=lambda r: (r[0], r[1]))
    hdr = ["root_cause", "case", "stratum", "elements", "charge/mult", "method", "basis", "ecp_mode", "partition", "oracle",
           "measured", "expected", "first_error_line"]
    with open(root / "chemspace_failures.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    skipped = [(k, r["skipped"]) for k, r in sorted(res.items()) if "skipped" in r]
    with open(root / "chemspace_skipped.tsv", "w") as f:
        f.write("case\treason\n" + "".join("%s\t%s\n" % s for s in skipped))
    farm = load_results(root, a.farm_tag) if a.farm_tag else {}
    th = ["case", "stratum", "size_class", "atoms", "nbf", "grid_points", "reflections", "method", "basis", "partition",
          "threads", "wall_total", "wfn_scf_and_io", "occ_scf_iterations", "grid", "weights", "density", "ft_tsc", "setup",
          "extra_partition_weights", "farm_wall_total", "farm_ft_tsc", "failed_oracles"]
    trows = []
    for k, r in sorted(res.items()):
        if "prod" not in r or r["prod"]["rc"] != 0:
            continue
        m, p = metas[k], r["prod"]
        s = p["stages"]
        other = p["wall"] - s["total_breakdown"]
        fr = farm.get(k, {}).get("prod")
        trows.append([k, m["stratum"], m["size_class"], len(m["elements"]), m["nbf"], p.get("grid"), p.get("nrefl"), m["method"],
                      m["basis"], "hirshfeld", a.cpus, "%.3f" % p["wall"], "%.3f" % other,
                      "%.3f" % p["scf"] if p.get("scf") is not None else "", "%.3f" % s["grid"], "%.3f" % s["weights"],
                      "%.3f" % s["density"], "%.3f" % s["ft_tsc"], "%.3f" % s["setup"],
                      "%s:%.3f" % (r["part"]["name"], r["part"]["stages"]["weights"]) if "part" in r else "",
                      "%.3f" % fr["wall"] if fr and fr["rc"] == 0 else "", "%.3f" % fr["stages"]["ft_tsc"] if fr and fr["rc"] == 0 else "",
                      ",".join(sorted({x["oracle"] + ":" + x["partition"] for x in r.get("fail", [])})) or "-"])
    with open(root / "chemspace_timing.tsv", "w") as f:
        f.write("\t".join(th) + "\n")
        for r in trows:
            f.write("\t".join(str(x) for x in r) + "\n")
    # summary: throughput, fits, dominant stage per size class
    lines = ["# chemspace timing summary (%d cases whose production run wrote its table)" % len(trows)]
    tot = sum(float(r[11]) for r in trows)
    lines.append("setting 1, one process x %d threads: %d cases in %.0f s of production runs, %.1f cases/h" % (a.cpus, len(trows), tot, 3600 * len(trows) / max(tot, 1e-9)))
    if farm:
        both = [r for r in trows if r[20]]
        if both:
            w1, w2 = sum(float(r[11]) for r in both), sum(float(r[20]) for r in both)
            lines.append("on the %d cases run both ways: setting 1 %.0f s -> %.1f cases/h; setting 2 (%d copies x %d threads) sum of walls %.0f s"
                         " -> %.1f cases/h with %d copies at once (%.2fx)" % (len(both), w1, 3600 * len(both) / w1, a.farm_copies, a.farm_threads,
                                                                           w2, 3600 * len(both) * a.farm_copies / w2, a.farm_copies, w1 * a.farm_copies / w2))
    cols = {"wfn_scf_and_io": 12, "grid": 14, "weights": 15, "density": 16, "ft_tsc": 17}
    for sc in ["tiny", "small", "medium", "large", "scaling"]:
        rs = [r for r in trows if r[2] == sc]
        if not rs:
            continue
        sums = {k: sum(float(r[i]) for r in rs) for k, i in cols.items()}
        tot = sum(sums.values())
        lines.append("%-8s n=%3d  " % (sc, len(rs)) + "  ".join("%s %4.1f%%" % (k, 100 * v / tot) for k, v in sums.items()) +
                     "  -> dominant: " + max(sums, key=sums.get))
    for st in sorted({r[1] for r in trows}):
        rs = [r for r in trows if r[1] == st]
        if len(rs) < 4:
            continue
        for xname, xi in (("atoms", 3), ("nbf", 4), ("grid_points", 5)):
            x = np.array([float(r[xi]) for r in rs if r[xi]])
            for yname, yi in (("wall", 11), ("ft_tsc", 17), ("wfn_scf_and_io", 12)):
                y = np.array([max(float(r[yi]), 1e-3) for r in rs if r[xi]])
                if len(x) >= 4 and np.ptp(np.log(x)) > 0.3:
                    b, la = np.polyfit(np.log(x), np.log(y), 1)
                    lines.append("fit %-9s %-15s vs %-11s: t = %.3g * x^%.2f" % (st, yname, xname, math.exp(la), b))
    (root / "chemspace_timing_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(len(rows), "failure rows;", len(skipped), "skipped")


def cmd_subset(a):
    """Copy the default-set inputs (xyz, toml, cif, hkl, expectations) into tests/chemspace/cases for ChemspaceTests."""
    src, dst = pathlib.Path(a.dir), pathlib.Path(a.to)
    dst.mkdir(parents=True, exist_ok=True)
    lines = []
    for p in sorted(src.iterdir()):
        if not (p / "case.json").exists():
            continue
        m = json.loads((p / "case.json").read_text())
        q = dst / m["id"]
        q.mkdir(exist_ok=True)
        write_toml(q / "mol.toml", "mol.xyz", m, 2)
        for f in ("mol.xyz", "mol.cif"):
            shutil.copy(p / f, q / f)
        write_hkl(q / "low.hkl", low_hkl(m["box"], 8.0))
        acc = 3
        lines.append("%s %s %d %d %d %d %s" % (m["id"], m["partition"], m["nel"] - m["n_core"], m["charge"], m["n_core"], acc, m["stratum"]))
    (dst / "cases.txt").write_text("# id partition valence_electrons charge ecp_core_electrons acc stratum\n" + "\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    g = sp.add_parser("generate")
    g.add_argument("--out", required=True)
    g.add_argument("--set", choices=["full", "default"], default="full")
    g.add_argument("--seed", type=int, default=20261128)
    g.add_argument("--cpus", type=int, default=os.cpu_count())
    r = sp.add_parser("run")
    r.add_argument("--dir", required=True)
    r.add_argument("--exe", required=True)
    r.add_argument("--cpus", type=int, default=os.cpu_count())
    r.add_argument("--jobs", type=int, default=1)
    r.add_argument("--tag", default="all")
    r.add_argument("--only", default="")
    r.add_argument("--redo", action="store_true")
    r.add_argument("--checks", default="acc,part,det,trans,scf")
    p = sp.add_parser("pyscf")
    p.add_argument("--dir", required=True)
    p.add_argument("--exe", required=True)
    p.add_argument("--cpus", type=int, default=os.cpu_count())
    p.add_argument("--skip", default="", help="comma-separated case ids already done")
    t = sp.add_parser("tables")
    t.add_argument("--dir", required=True)
    t.add_argument("--tag", default="all")
    t.add_argument("--cpus", type=int, default=os.cpu_count())
    t.add_argument("--farm_tag", default="")
    t.add_argument("--farm_copies", type=int, default=4)
    t.add_argument("--farm_threads", type=int, default=1)
    t.add_argument("--causes", default=str(REPO / "tests" / "chemspace" / "root_causes.json"))
    s = sp.add_parser("subset")
    s.add_argument("--dir", required=True)
    s.add_argument("--to", required=True)
    a = ap.parse_args()
    dict(generate=cmd_generate, run=cmd_run, pyscf=cmd_pyscf, tables=cmd_tables, subset=cmd_subset)[a.cmd](a)


if __name__ == "__main__":
    main()
