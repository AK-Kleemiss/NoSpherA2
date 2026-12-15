#!/usr/bin/env python3
"""PySCF references for DUSK's CASCI / FCI (dusk/ci.hpp), read by tests/src/CiOccTests.cpp.

python3 ci_reference.py   (PySCF 2.14; writes ref_<case>.txt beside this script)

The basis is read from dusk/data/basis/<name>.gbs, so both programs use the same functions (PySCF's own Li
cc-pVDZ differs; the references were made with occ's share/basis JSON, whose functions are the same). RHF to 1e-12, then CASCI on the canonical RHF orbitals (direct_spin1, fix_spin_ to
the singlet, nroots roots, conv_tol 1e-13). Everything compared is invariant under the AO order and the MO phases:
energies; per root rho_alpha, rho_beta, the spin-summed on-top pair density P2(r) = sum_tuvw G_tuvw phi_t phi_u
phi_v phi_w (r) and its alpha-beta part at fixed points (bohr); and, where marked, G in the root-0 natural orbitals
with each NO's sign fixed by phi(r0) > 0 (r0 the first point).
"""
import os
import numpy as np
from pyscf import gto, scf, mcscf, fci

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = [
    # name, xyz, basis, ncas, nelecas, nroots, G in NOs
    ("water_cas44", "water.xyz", "cc-pvdz", 4, 4, 1, True),
    ("water_cas66", "water.xyz", "cc-pvdz", 6, 6, 1, True),
    ("lih_fci", "lih.xyz", "cc-pvdz", None, None, 1, False),
    ("n2_110_cas66", "n2_110.xyz", "cc-pvdz", 6, 6, 2, False),
    ("n2_200_cas66", "n2_200.xyz", "cc-pvdz", 6, 6, 2, False),
]

POINTS = np.array([[0.1 * i - 0.7, 0.13 * ((i * 7) % 11) - 0.6, 0.11 * ((i * 5) % 13) - 0.4] for i in range(16)])


def dusk_basis(name, symbols):
    """Each shell of DUSK's Gaussian94 file as its own shell, zero coefficients dropped."""
    path = os.path.join(HERE, "..", "..", "dusk", "data", "basis", name + ".gbs")
    out, sym, shells = {}, None, []
    for line in open(path):
        f = line.split()
        if not f or f[0].startswith("!"):
            continue
        if f[0] == "****":
            if sym in symbols:
                out[sym] = shells
            sym = None
        elif sym is None:
            sym, shells = f[0], []
        elif f[0][0].isalpha():
            shells.append(["SPDFGHI".index(f[0][0].upper())])
        elif float(f[1].replace("D", "E")) != 0.0:
            shells[-1].append([float(f[0].replace("D", "E")), float(f[1].replace("D", "E"))])
    return out


def read_xyz(name):
    lines = open(os.path.join(HERE, name)).read().splitlines()
    return "\n".join(lines[2:2 + int(lines[0])])


def main():
    for name, xyz, basis, ncas, nelecas, nroots, full in CASES:
        atom = read_xyz(xyz)
        mol = gto.M(atom=atom, basis=dusk_basis(basis, [l.split()[0] for l in atom.splitlines()]), unit="Angstrom",
                    spin=0, cart=False, verbose=0)
        mf = scf.RHF(mol)
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-9
        mf.kernel()
        if ncas is None:
            ncas, nelecas = mf.mo_coeff.shape[1], mol.nelectron
        mc = mcscf.CASCI(mf, ncas, nelecas)
        mc.fcisolver = fci.direct_spin1.FCI(mol)
        mc.fcisolver.conv_tol = 1e-13
        mc.fcisolver.nroots = nroots
        mc.fix_spin_(ss=0.0, shift=0.5)
        mc.kernel()
        e = np.atleast_1d(mc.e_tot)
        cis = mc.ci if nroots > 1 else [mc.ci]
        # the Davidson stops on the energy (conv_tol 1e-13 leaves ~3e-7 in an excited root's vector); a small space is
        # diagonalised densely and each root replaced by the eigenvector at its energy
        na_str = fci.cistring.num_strings(ncas, nelecas // 2)
        if na_str * na_str <= 4000:
            h1, ecore = mc.get_h1eff()
            h2 = mc.fcisolver.absorb_h1e(h1, mc.get_h2eff(), ncas, nelecas, 0.5)
            dim = na_str * na_str
            H = np.empty((dim, dim))
            for i in range(dim):
                v = np.zeros(dim); v[i] = 1.0
                H[:, i] = mc.fcisolver.contract_2e(h2, v.reshape(na_str, na_str), ncas, nelecas).ravel()
            w, X = np.linalg.eigh(0.5 * (H + H.T))
            new = []
            for ek in e:
                j = int(np.argmin(abs(w + ecore - ek)))
                new.append(X[:, j].reshape(na_str, na_str))
                e[list(e).index(ek)] = w[j] + ecore
            cis = new
        phi = mol.eval_gto("GTOval_sph", POINTS) @ mf.mo_coeff[:, mc.ncore:mc.ncore + ncas]
        out = [f"nroots {nroots}", "energies " + " ".join(f"{x:.12f}" for x in e),
               "ncore %d ncas %d nelecas %d" % (mc.ncore, ncas, nelecas),
               "points " + " ".join(f"{x:.6f}" for x in POINTS.ravel())]
        for k, ci in enumerate(cis):
            (d1a, d1b), (d2aa, d2ab, d2bb) = mc.fcisolver.make_rdm12s(ci, ncas, nelecas)
            d1, d2 = mc.fcisolver.make_rdm12(ci, ncas, nelecas)
            vals = {"rho_a": np.einsum("pt,tu,pu->p", phi, d1a, phi), "rho_b": np.einsum("pt,tu,pu->p", phi, d1b, phi),
                    "p2": np.einsum("pt,pu,pv,pw,tuvw->p", phi, phi, phi, phi, d2),
                    "p2ab": np.einsum("pt,pu,pv,pw,tuvw->p", phi, phi, phi, phi, d2ab)}
            for key, v in vals.items():
                out.append(f"root {k} {key} " + " ".join(f"{x:.12e}" for x in v))
            if full and k == 0:
                n, U = np.linalg.eigh(d1)
                U = U[:, ::-1]
                U = U * np.sign(phi[0] @ U)
                G = np.einsum("tuvw,ta,ub,vc,wd->abcd", d2, U, U, U, U)
                out.append("no_occ " + " ".join(f"{x:.12e}" for x in n[::-1]))
                out.append("G_no " + " ".join(f"{x:.12e}" for x in G.ravel()))
        open(os.path.join(HERE, f"ref_{name}.txt"), "w").write("\n".join(out) + "\n")
        print(name, e)


if __name__ == "__main__":
    main()
