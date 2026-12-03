"""PySCF references for occ's unrestricted TDA/RPA (tests/src/TddftOccTests.cpp, Uks* tests).

    python tddft_uks_reference.py     # writes ref_ch3_<method>_uks.txt next to this file

The methyl radical (planar, C-H 1.079 A), doublet, def2-SVP, spherical, UHF and UKS (PBE, PBE0) converged to 1e-11, DFT
on PySCF grid level 9.
A and B come from tdscf.uhf.get_ab and are diagonalised densely (alpha pairs then beta pairs, no spin adaptation, so
the roots of every spin state of the doublet appear, as in PySCF's TDU); X and Y are normalised to
sum X^2 - Y^2 = 1 over both spins, the transition dipole is sum_s (X + Y)_s <i|r|a>_s and f = 2/3 omega |mu|^2. The
dense roots are checked against PySCF's own Davidson (tdscf.TDA / TDDFT on the UKS object).
"""
import pathlib
import numpy as np
from pyscf import gto, dft, tdscf

HERE = pathlib.Path(__file__).resolve().parent


def dense(mf, tda, n=5):
    (Aaa, Aab, Abb), (Baa, Bab, Bbb) = tdscf.uhf.get_ab(mf)
    noa, nva, nob, nvb = Aaa.shape[0], Aaa.shape[1], Abb.shape[0], Abb.shape[1]
    na, nb = noa * nva, nob * nvb
    A = np.block([[Aaa.reshape(na, na), Aab.reshape(na, nb)], [Aab.reshape(na, nb).T, Abb.reshape(nb, nb)]])
    B = np.block([[Baa.reshape(na, na), Bab.reshape(na, nb)], [Bab.reshape(na, nb).T, Bbb.reshape(nb, nb)]])
    mol = mf.mol
    r = mol.intor("int1e_r")
    Ca, Cb = mf.mo_coeff
    occa, occb = mf.mo_occ
    da = np.einsum("xij,ip,jq->xpq", r, Ca[:, occa > 0], Ca[:, occa == 0]).reshape(3, na)
    db = np.einsum("xij,ip,jq->xpq", r, Cb[:, occb > 0], Cb[:, occb == 0]).reshape(3, nb)
    d = np.hstack([da, db])
    if tda:
        w, v = np.linalg.eigh(A)
        xpy = v
    else:
        s, U = np.linalg.eigh(A - B)
        T = U @ np.diag(np.sqrt(s)) @ U.T
        w2, Z = np.linalg.eigh(T @ (A + B) @ T)
        keep = w2 > 0
        w = np.sqrt(w2[keep])
        xpy = T @ Z[:, keep] / np.sqrt(w)
    out = []
    for k in range(n):
        mu = d @ xpy[:, k]
        out.append((w[k], 2 / 3 * w[k] * mu @ mu))
    return out


mol = gto.M(atom="C 0 0 0; H 1.079 0 0; H -0.5395 0.934441 0; H -0.5395 -0.934441 0", basis="def2-svp",
            cart=False, spin=1, verbose=0)
with open(HERE / "ch3.xyz", "w") as f:
    f.write("4\nmethyl radical, planar, C-H 1.079 A\nC 0 0 0\nH 1.079 0 0\nH -0.5395 0.934441 0\nH -0.5395 -0.934441 0\n")
import sys
from pyscf import scf
for method in (sys.argv[1:] or ("hf", "pbe", "pbe0")):
    if method == "hf":
        mf = scf.UHF(mol)
    else:
        mf = dft.UKS(mol)
        mf.xc = method
        mf.grids.level = 9
    mf.conv_tol = 1e-11
    mf.kernel()
    out = ["energy %.12f" % mf.e_tot, "s2 %.8f" % mf.spin_square()[0]]
    for kind in ("tda", "rpa"):
        d = dense(mf, kind == "tda")
        td = (tdscf.TDA if kind == "tda" else tdscf.TDDFT)(mf)
        td.nstates = 8
        td.conv_tol = 1e-10
        td.kernel()
        dev = max(abs(a - b[0]) for a, b in zip(sorted(td.e)[:5], d))
        print(method, kind, "dense vs PySCF Davidson", "%.2e" % dev)
        out.append("%s_e %s" % (kind, " ".join("%.12f" % v[0] for v in d)))
        out.append("%s_f %s" % (kind, " ".join("%.12e" % v[1] for v in d)))
    (HERE / ("ref_ch3_%s_uks.txt" % method)).write_text("\n".join(out) + "\n")
    print(method, "done", out)
