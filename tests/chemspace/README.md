# Chemical-space sweep of the tsc pipeline

`scripts/chemspace_sweep.py` generates a stratified set of molecules, runs each through the pipeline (DUSK SCF via
`-occ`, grid, partition, `.tscb`), checks reference-free oracles and tabulates failures and timings. The default
ctest subset lives in `cases/` and runs as `ChemspaceTests` (tests/src/ChemspaceTests.cpp).

The set was generated and first run on occ (2026-11); on DUSK the basis sets and ECP cores come from
`dusk/data/basis/*.gbs` (`DUSK_BASIS_DIR`), so cases in a basis DUSK does not ship (3-21G, MINI, cc-pV5Z, ...) are
skipped. DUSK's SCF log carries no timing and no <S^2>: the `scf` timing column and `s2_occ` stay empty.

## Rerun

```sh
python scripts/chemspace_sweep.py generate --out sweep                       # 203 cases, seed 20261128
python scripts/chemspace_sweep.py run --dir sweep --exe build/release-linux/bin/NoSpherA2 --cpus 4 --tag all
python scripts/chemspace_sweep.py run --dir sweep --exe ... --cpus 1 --jobs 4 --tag farm --checks none   # farm timing
python scripts/chemspace_sweep.py pyscf --dir sweep --exe ...                # oracles 7 and 8 (pip install pyscf)
python scripts/chemspace_sweep.py tables --dir sweep --tag all --farm_tag farm
python scripts/chemspace_sweep.py generate --out subset --set default && \
python scripts/chemspace_sweep.py subset --dir subset --to tests/chemspace/cases
```

`run` appends one JSON line per case to `results_<tag>.jsonl` and skips cases already there (`--redo` to repeat).
The full set needs RDKit (`pip install rdkit`) for the SMILES-built molecules and downloads PDB 1YK4 (rubredoxin,
files.rcsb.org) for the three scaling cut-outs; without it those three are left out. Nothing here comes from the CSD.

## Strata

| stratum | what |
|---|---|
| main | the 25 molecules of `tests/nbo_reference_v2/data` (their charge and multiplicity from the ORCA inputs) and 54 RDKit-built organics, strained rings (cyclopropane, bicyclobutane, cubane), hypervalent SF6, PF5, SF4 |
| ions | anions to -2 and cations to +1 built from SMILES |
| mindless | 36 random molecules: elements drawn from H-Kr main group with weights, placed by covalent radii, rejected on clashes, charge -1/0/+1, lowest multiplicity or a triplet |
| 3d | 18 ML4/ML6/ML2 complexes with Cl, F, O, NH3, H2O, CO, CN ligands, charges -4..+3, multiplicities 1-6 (UHF), Fe/Co/Ni metallocenes |
| 4d5d_ecp | 25 heavy-element complexes and salts with def2-SVP and `-ECP 1` |
| 4d5d_ae | 7 heavy-element cases all-electron (sto-3g to Xe, MINI beyond) |
| 4f5f | La, Ce, Gd (octet), Lu, Eu, Yb chlorides with def2-SVP + ECP; UF6 (no basis in DUSK: skipped, listed) |
| salts | separated ions in one cell: NH4Cl, NaBF4, guanidinium nitrate, K2SO4, MgCl2, [Co(NH3)6]Cl3 |
| basis | def2-TZVP, def2-SVPD (diffuse), def2-QZVP, cc-pV5Z (h) and cc-pV6Z (i) on small molecules; sto-3g, 3-21G |
| large | RDKit peptides and alkanes, 47-146 atoms |
| scaling | rubredoxin (1YK4) cut-outs of 300, 400, 500 atoms around the centroid, HF/sto-3g, `-dmin 2.0` |

Methods rotate over HF, PBE, PBE0 and r2SCAN (DFT with def2-universal-jkfit and the grid of
`tests/alanine_integrated_occ/alanine.toml`). Every molecule sits in a P1 box with a 10 A margin (cubic for the
metamorphic subset), `-dmin 0.8`, `-acc 2`, Hirshfeld; the extra partition rotates Becke, TFVC, MBIS, EMBIS.
Budget: 1500 basis functions (3000 for the scaling cut-outs) and a wall cap of 1800 s per run; cases over it are
skipped and listed in `chemspace_skipped.tsv`.

## Oracles and tolerances

1. exit 0, no exception text, wall within 10x the median of the size class (tiny <= 5, small <= 20, medium <= 60,
   large <= 150 atoms).
2. no NaN/Inf in the table or the SCF energy.
3. valence electron count (the log's total minus the ECP cores GridManager adds to it) within 1e-3 of N - core at
   `-acc 2`; for Hirshfeld, `-acc 1/3` on a low-order reflection list: the acc 3 error at most the acc 1 error and
   at most 1e-3.
4. charges (printed to 1e-3) sum to the molecular charge within 1e-3 + 5e-4 per atom; one row per atom. F(000):
   sum over atoms of f(0), Lagrange-extrapolated in s^2 from h00/0k0/00l with h = 1..3, equals the integrated valence
   density plus the ECP cores within 2e-3 + 2e-5 N. With `-ECP 1` NoSpherA2 adds per ECP atom the Thakkar core of its
   n_core electrons (f_core(0) = n_core) and the def2 valence correction Gaussians (`ECPs_corrections.cpp`), whose
   f(0) = sum c (pi/z)^1.5 is zero to 1e-5 for every Rb-Rn row: F(000) = N, the all-electron count.
5. translation in the box (wavefunction coordinates and CIF shifted together): table unchanged to 1e-6 relative;
   in the cubic-box subset with an HF re-run: 90 degree rotation about c maps f(h) to f(Rh) within 1e-4 relative,
   a general rotation keeps the charges within 2e-3 e and the energy within 1e-7 Eh, an atom permutation permutes
   the table (matched by scatterer id) within 1e-6 relative.
6. `-cpus 1` against all cores on the same wavefunction: tables equal within 1e-12 relative; SCF with `threads`
   1 against all: energies within 1e-9 Eh.
7. PySCF (about 20 cases, `pyscf` command): HF without density fitting on both sides within 1e-6 Eh, UHF <S^2>,
   the density at 200 points around the atoms from PySCF's molden and the `-occ` fchk against PySCF's own.
8. the PySCF molden, its `-gbw2wfn` wfn and wfx give the same density.

## Files

`chemspace_failures.tsv` (one row per case, partition and oracle, grouped by root cause through
`root_causes.json`), `chemspace_skipped.tsv`, `chemspace_timing.tsv` (per stage: SCF/read and I/O, grid,
weights, density, transform; both thread settings), `chemspace_timing_summary.txt` (throughput, dominant stage per
size class, power-law fits against atoms, basis functions and grid points per stratum).
