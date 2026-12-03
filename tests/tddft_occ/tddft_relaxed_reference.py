"""Finite-field references for occ's relaxed (Z-vector) TD difference density (tests/src/TddftOccTests.cpp).

    python tddft_relaxed_reference.py     # writes ref_water_relaxed.txt next to this file

Water (water.xyz, def2-SVP, spherical), first singlet, HF / PBE / PBE0, TDA and RPA. A uniform field F along z enters
the core Hamiltonian as h + F z (z the electron's coordinate operator, int1e_r about the origin), the SCF (1e-12, DFT
grid level 9) and the TD roots (conv_tol 1e-11) are recomputed, and d omega / dF_z = tr(dP_relaxed z) comes from the
five-point stencil at F = +-1e-3, +-2e-3 au. The unrelaxed value tr(dP_unrelaxed z) of the zero-field root is written
beside it.
"""
import pathlib
import numpy as np
from pyscf import gto, scf, dft, tdscf

HERE = pathlib.Path(__file__).resolve().parent
mol = gto.M(atom=str(HERE / "water.xyz"), basis="def2-svp", cart=False, verbose=0)
z = mol.intor("int1e_r")[2]
h0 = mol.intor("int1e_kin") + mol.intor("int1e_nuc")


def omega(method, tda, F):
    mf = scf.RHF(mol) if method == "hf" else dft.RKS(mol)
    if method != "hf":
        mf.xc = method
        mf.grids.level = 9
    mf.get_hcore = lambda *a: h0 + F * z
    mf.conv_tol = 1e-12
    mf.kernel()
    td = (tdscf.TDA if tda else tdscf.TDDFT)(mf)
    td.nstates = 3
    td.conv_tol = 1e-11
    td.kernel()
    return td.e[0], mf, td


out = []
h = 1e-3
for method in ("hf", "pbe", "pbe0"):
    for kind in ("tda", "rpa"):
        tda = kind == "tda"
        w = {s: omega(method, tda, s * h)[0] for s in (-2, -1, 1, 2)}
        d = (8 * (w[1] - w[-1]) - (w[2] - w[-2])) / (12 * h)
        w0, mf, td = omega(method, tda, 0.0)
        x, y = td.xy[0]
        y = y if not tda else 0 * x
        no = x.shape[0]
        C = mf.mo_coeff
        # PySCF's X, Y: sum X^2 - Y^2 = 1/2 per spin; spin-summed unrelaxed difference density 2 (X X^T + Y Y^T)
        dm = np.zeros((C.shape[1],) * 2)
        dm[no:, no:] = 2 * (x.T @ x + y.T @ y)
        dm[:no, :no] = -2 * (x @ x.T + y @ y.T)
        unrel = np.einsum("ij,ji->", C @ dm @ C.T, z)
        out.append("%s_%s omega %.12f relaxed_dz %.10f unrelaxed_dz %.10f" % (method, kind, w0, d, unrel))
        print(out[-1], flush=True)
(HERE / "ref_water_relaxed.txt").write_text("\n".join(out) + "\n")
