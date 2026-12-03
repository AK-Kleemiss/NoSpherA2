"""The -xcw_casci and -xcw_excited fixture: stretched H2 (1.6 A, sto-3g) in a 6 A P1 box, reflections to
sin(theta)/lambda 0.625, sigma 1 % of I.
h2.hkl: F^2 from the lambda-0 RHF density (c_0^2 = 1 over the RHF orbitals), seed 31.
h2_exc.hkl: F^2 from the lambda-0 CASCI(2,2) density, seed 32. In sto-3g that is (2 - p) sigma^2 + p sigma*^2 with
p = 2 c_3^2 = 0.313667, which is D(p) of CIS root 0, so -xcw_excited 0 should find that p.
Usage: python make_fixture.py <NoSpherA2 executable> <scratch dir>; writes h2.cif, h2.hkl and h2_exc.hkl next to this file."""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "xcw_matrix"))
import make_fixture as mf  # noqa: E402

exe, work = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
work.mkdir(parents=True, exist_ok=True)
A, R, U = 6.0, 1.6, 0.02
cell = (A, A, A, 90.0, 90.0, 90.0)
ops = ["+X,+Y,+Z"]
atoms = [("H1", "H", (0.5 - 0.5 * R / A, 0.5, 0.5), U), ("H2", "H", (0.5 + 0.5 * R / A, 0.5, 0.5), U)]
mf.write_model_cif(HERE / "h2.cif", cell, "P 1", ops, atoms)
(work / "h2.cif").write_text((HERE / "h2.cif").read_text())
refl = mf.unique_hkl(cell, ops, 0.625)
settings = "normal normal_conv params 2 basis_set sto-3g max_iter 100 charge 0 mult 1 rhf start 0 step_size 0.01 end 0"
F = mf.truth_amplitudes(exe, work, "h2.cif", refl, settings)
(HERE / "h2.hkl").write_text("".join(mf.observe(F, refl, 100.0, 0.0, 0.01, 0.1, 31)))
F = mf.truth_amplitudes(exe, work, "h2.cif", refl, settings, extra=("-xcw_casci", "2", "2"))
(HERE / "h2_exc.hkl").write_text("".join(mf.observe(F, refl, 100.0, 0.0, 0.01, 0.1, 32)))
print(len(refl), "reflections")
