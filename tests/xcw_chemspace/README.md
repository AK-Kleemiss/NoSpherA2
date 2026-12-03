# Chemical-space sweep of XCW fitting

`scripts/xcw_chemspace_sweep.py` builds crystals and synthetic data with a known truth, runs `-do_XCW` on them,
checks the result against the truth and tabulates failures and timings. Structures, cells and data come from the
helpers of `tests/xcw_matrix/make_fixture.py` (`parse_ops`, `cell_matrix`, `write_model_cif`, `unique_hkl`,
`truth_amplitudes`, `observe`), the NH3 fixture being their first user. The default ctest subset lives in `cases/`
and runs as `XcwChemspaceTests` (tests/src/XcwChemspaceTests.cpp).

## Rerun

```sh
export OCC_DATA_PATH=$PWD/occ/share
python scripts/xcw_chemspace_sweep.py generate --out xsweep                  # 100 cases, seed 20261128
python scripts/xcw_chemspace_sweep.py run --dir xsweep --exe build/release-linux/bin/NoSpherA2 --cpus 4 --tag all
python scripts/xcw_chemspace_sweep.py run --dir xsweep --exe ... --cpus 1 --jobs 4 --tag farm --checks none
python scripts/xcw_chemspace_sweep.py pyscf --dir xsweep --tag all           # oracle 3 (pip install pyscf)
python scripts/xcw_chemspace_sweep.py tables --dir xsweep --tag all --farm_tag farm
python scripts/xcw_chemspace_sweep.py generate --out xsub --set default && \
python scripts/xcw_chemspace_sweep.py run --dir xsub --exe ... --tag all && \
python scripts/xcw_chemspace_sweep.py subset --dir xsub --to tests/xcw_chemspace/cases
```

RDKit builds the molecules from SMILES; PySCF supplies the point-charge Mulliken charges of the embedded truth and
the lambda 0 reference.

## Cases

Per case: a cell (P1, P-1, P2_1/c with beta 97, P2_12_12_1, P2_13 for NH3 on the threefold axis) packed as tight as
the contact distances allow (2.0 A to H, 2.9 A otherwise), U_iso 0.018 / 0.03 A^2, zero dispersion; the unique
reflections to a d_min drawn from 0.5-0.9 A; the truth; I_obs = (K F)^2 + N(0, sigma), sigma(I) =
sqrt(G I + (P I)^2 + B^2) with (K, G, P, B) clean (10, 0.1, 0, 0.5), medium (10, 1, 0.01, 2) or poor
(10, 4, 0.04, 10), seed 31; one in five with SHELX extinction x = 0.1 in the truth and refined in the fit.

| stratum | what |
|---|---|
| organic | 20 SMILES molecules (water to dodecane, glycine zwitterion, inositol), alanine in its own P2_12_12_1 cell (tests/alanine_integrated_occ), four grown and two mask variants |
| SPCl | 11 molecules with S, P, Cl (S8 ring, phosphoric acid, CCl4) |
| special | six centrosymmetrised molecules on the inversion centre of P-1 (asymmetric unit half the molecule, `grown` to the whole) and NH3 on the threefold axis of P2_13 |
| 3d | ZnCl4 2-, CuCl2 -, Zn(NH3)4 2+, Cu(NH3)2 +; FeCl4 - (6), CoCl4 2- (4), NiCl4 2- (3), MnCl4 2- (6), FeCl4 2- (5), CuCl4 2- (2), UHF |
| 4d5d_heavy | Ag, Pd, Pt, I, Hg: with def2-SVP (an ECP basis, which XCW has to refuse), with sto-3g where it reaches, and all-electron with x2c-SVPall (truth x2c-TZVPall) |
| open_shell | NO2, O2, CH3, NO, allyl, CN radicals, UHF |
| salts / ions | NH4Cl, NaNO3, guanidinium formate, (NH4)2ZnCl4 with the ions as separate fragments; formate, NH4+, HSO4-, guanidinium alone |
| zprime2 | two molecules in the asymmetric unit of P1 |
| wrong_model | water fitted with charge -2, triplet O2 fitted as a singlet |
| correlated | CCSD(T)/cc-pVDZ truth through `-occ` for H2O, NH3, HF, H2CO; MP2 and CCSD for H2O and H2CO (the ladder) |
| embedded | urea and glycine zwitterion in P2_1/c, truth HF/def2-TZVP inside the point charges of every image within 9 A (`[scf] point_charge_file` of `-occ`), each fitted ungrown and grown |

Fits use sto-3g (truth def2-SVP), def2-SVP (truth def2-TZVP) or x2c-SVPall (truth x2c-TZVPall), `normal
normal_conv`, lambda 0 to 0.04 in steps of 0.01, or to 0.1 with `gaussian_halt` for about a third. The grid
partition rotates Hirshfeld, Becke, TFVC, MBIS, EMBIS; every fifth organic/SPCl/3d case runs `-xcw_partition ri`.
Budget: 400 fit and 900 truth basis functions, 40000 reflections, 1500 s per run; cases over it are skipped and
listed in `xcw_skipped.tsv`.

The truth of the correlated and embedded cases is not an XCW run: its tsc (`-cif` + `-dmin`) is summed in the
script, F(h) = sum_j sum_ops f_j(hR) T_j exp(2 pi i h.(Rx + t)). On the Hartree-Fock truth of water in P1, P-1,
P2_1/c and P2_12_12_1 that route reproduces the lambda 0 `-print_F` amplitudes to R 1e-5 (max 6.5e-6 relative).

## Oracles and tolerances

1. exit 0, no exception text, wall within 10x the median of the size class.
2. no NaN/Inf in the lambda rows, SCF.log or the F_calc and phase columns of `-print_F`.
3. lambda 0 against PySCF (`pyscf` command), with the basis taken from XCW's own fchk so the two use the same
   functions: XCW's SCF has exact integrals unless `df_basis` is set (it is not here), so 1e-6 Eh; UHF <S^2> of
   XCW's orbitals against PySCF's.
4. every planned lambda converged (`SCF converged`), or an explicit halt or stop line; no solve at max_iter.
5. the criterion falls over the scan; R against the truth |F| (relative scale fitted) at the last lambda not above
   lambda 0, and within 2 % of its minimum along the scan (past that the fit has left the truth).
6. electron count of the last fitted density (`-partition`) within 2e-3 of N.
7. the P-1 grown description and its P1 expansion (whole molecule, one operation): lambda 0 energy within 1e-7 Eh,
   |F_calc| within 1e-4 relative.
8. on one case per stratum: `-cpus 1` against all cores (1e-8 Eh over the scan), `save_eri` then `read_eri`
   (1e-9 Eh), `-xcw_incremental` (1e-6 Eh).

The wrong-model cases pass only if the run fails cleanly or reports the mismatch; the def2 heavy-atom cases only if
the ECP basis is refused with a message.

## Files

`xcw_failures.tsv`, `xcw_skipped.tsv`, `xcw_timing.tsv` (ERI setup, initial guess, SCF iterations, J/K per build,
Fock builds and Hessian products, structure factors + perturbation, partition weights, `.tscb` writing, iterations
per lambda; both thread settings), `xcw_timing_summary.txt`, `pyscf_lambda0.json`.
