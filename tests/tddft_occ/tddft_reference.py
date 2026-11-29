"""PySCF references for occ's TDA/RPA (tests/src/TddftOccTests.cpp).

    python tddft_reference.py        # writes ref_<mol>_<method>.txt next to this file

def2-SVP, spherical, RHF/RKS converged to 1e-11; DFT on PySCF grid level 9 (the test runs occ on its densest grid,
so the remaining difference is grid). Per method and kind (tda/rpa x singlet/triplet) the five lowest excitation
energies (Eh) and oscillator strengths, and for the first singlet the Mulliken charges of the unrelaxed difference
density (PySCF's X, Y with sum X^2 - Y^2 = 1/2 per spin, so the spin-summed density is 2 (X X^T + Y Y^T)).
"""
import pathlib
import numpy as np
from pyscf import gto, scf, dft, tdscf

HERE = pathlib.Path(__file__).resolve().parent
MOLS = {"water": "water.xyz", "formaldehyde": "formaldehyde.xyz", "ethylene": "ethylene.xyz"}
METHODS = ["hf", "pbe", "pbe0"]
# range-separated hybrids and meta-GGAs, water only: python tddft_reference.py rs
RS_METHODS = ["cam-b3lyp", "wb97x", "tpss", "r2scan"]


def run(mol, method):
    if method == "hf":
        mf = scf.RHF(mol)
    else:
        mf = dft.RKS(mol)
        mf.xc = method
        mf.grids.level = 9
    mf.conv_tol = 1e-11
    mf.kernel()
    return mf


def diff_density_mulliken(mol, mf, x, y):
    no = int((mf.mo_occ > 0).sum())
    C = mf.mo_coeff
    nv = C.shape[1] - no
    x = x.reshape(no, nv)
    y = y.reshape(no, nv) if y is not None else np.zeros((no, nv))
    d = np.zeros((C.shape[1], C.shape[1]))
    d[no:, no:] = 2 * (x.T @ x + y.T @ y)
    d[:no, :no] = -2 * (x @ x.T + y @ y.T)
    dao = C @ d @ C.T
    S = mol.intor("int1e_ovlp")
    pop = np.einsum("ij,ji->i", dao, S)
    q = np.zeros(mol.natm)
    for i, (a, _, _, _) in enumerate(mol.ao_labels(fmt=False)):
        q[a] += pop[i]
    return q


def dense_tda_singlet(mol, mf, n=5):
    """The lowest TDA singlets from PySCF's own A matrix (tdscf.rhf.get_ab), diagonalised densely: PySCF's Davidson
    returned five spurious roots near 0.01-0.03 Eh for HF ethylene, below the RPA ones, so the dense values are kept
    whenever the two disagree."""
    A, _ = tdscf.rhf.get_ab(mf)
    no, nv = A.shape[0], A.shape[1]
    w, v = np.linalg.eigh(A.reshape(no * nv, no * nv))
    C = mf.mo_coeff
    occ, vir = C[:, :no], C[:, no:]
    r = np.einsum("xij,ip,jq->xpq", mol.intor("int1e_r"), occ, vir)
    out = []
    for k in range(n):
        x = v[:, k].reshape(no, nv)
        mu = np.sqrt(2) * np.einsum("xpq,pq->x", r, x)
        out.append((w[k], 2 / 3 * w[k] * mu @ mu, x / np.sqrt(2)))
    return out


import sys
ONLY = sys.argv[1:]
RS = ONLY == ["rs"]
for name, xyz in MOLS.items():
    if RS and name != "water" or ONLY and not RS and name not in ONLY:
        continue
    mol = gto.M(atom=str(HERE / xyz), basis="def2-svp", cart=False, verbose=0)
    for method in (RS_METHODS if RS else METHODS):
        mf = run(mol, method)
        out = ["energy %.12f" % mf.e_tot]
        for kind in ("tda", "rpa"):
            for spin in ("singlet", "triplet"):
                td = (tdscf.TDA if kind == "tda" else tdscf.TDDFT)(mf)
                td.singlet = spin == "singlet"
                td.nstates = 5
                td.conv_tol = 1e-10
                td.kernel()
                e, f = list(td.e), list(td.oscillator_strength(gauge="length")) if spin == "singlet" else []
                x0, y0 = (td.xy[0][0], td.xy[0][1]) if spin == "singlet" else (None, None)
                if kind == "tda" and spin == "singlet":
                    d = dense_tda_singlet(mol, mf)
                    if max(abs(a - b[0]) for a, b in zip(e, d)) > 1e-8:
                        print(name, method, "tda singlet: Davidson", ["%.6f" % v for v in e], "dense", ["%.6f" % b[0] for b in d], "- dense kept")
                        e, f, x0 = [b[0] for b in d], [b[1] for b in d], d[0][2]
                out.append("%s_%s_e %s" % (kind, spin, " ".join("%.12f" % v for v in e)))
                if spin == "singlet":
                    out.append("%s_%s_f %s" % (kind, spin, " ".join("%.12e" % v for v in f)))
                    q = diff_density_mulliken(mol, mf, np.asarray(x0), None if kind == "tda" else np.asarray(y0))
                    out.append("%s_%s_dq %s" % (kind, spin, " ".join("%.12e" % v for v in q)))
        (HERE / ("ref_%s_%s.txt" % (name, method.replace("-", "")))).write_text("\n".join(out) + "\n")
        print(name, method, "done")
