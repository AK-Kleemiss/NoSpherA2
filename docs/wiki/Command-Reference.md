# Command reference

Every flag below was read out of the option parser in
`Src/core/options_parse.cpp` (`options::digest_io_options`,
`digest_run_options`, `digest_partition_options`, `digest_property_options`,
`digest_ri_options`, `digest_xcw_options`, `digest_dev_options`) and
`options::look_for_debug` in `Src/core/base/convenience.cpp`. Defaults come from
`struct options` in `Src/core/options.h` and `struct properties_options` in
`Src/core/properties/properties_options.h`.

Notation: `<x>` is required, `[x]` optional, `x|y` alternatives. Angstrom is
the unit unless stated otherwise.

Either separator works in every flag: `-rgbi_groups` and `-rgbi-groups` are the
same option (the `-nbo_*`/`-nrt_*` sub-options too), and the spelling in the tables is the canonical one. Case is not
normalised, so where a flag has an upper-case form it is listed separately.

**Before you compose a long command line, read
[flag order matters](Troubleshooting.md#flag-order-matters).** Several options
run inside the parser and stop it, so options placed after them are ignored
(the console names them on stderr, the log does not).

**Input forms.** Every analysis that reads one wavefunction takes it either way: right after its flag
(`-topology water.gbw`, `-npa water.gbw`) or from `-wfn` (`-wfn water.gbw -topology`), with `-wfn`
before or after the flag. Optional values then follow the flag directly: `-eli_analysis water.gbw 0.1 3`
and `-wfn water.gbw -eli_analysis 0.1 3` are the same run. A file after a flag that used to read only
`-wfn` (the cube flags, `-npa`, `-npa_summary`, `-ibo`) is taken when it exists and has an extension
the wavefunction reader knows; if `-wfn` names a different file the run is refused. With both forms
given, the flags that always took a file (`-topology`, `-eli_analysis`, `-nbo`, ...) and `-rgbi`, `-eqc`,
`-fukui_analysis` keep the order rule they had. The multi-file options (`-qtaim_eli`, `-polarizabilities`,
`-interaction_energy`, `-hirshfeld_surface`, `-atom_dens_diff`, ...) and `-nbo_parse` (an NBO output, not a
wavefunction) take their files only after the flag.

**SCF and analysis in one run.** `-dusk <file.toml>` in place of the wavefunction, before or after the flag, runs
the SCF on DUSK and hands the converged wavefunction to the analysis without rereading a file:
`-dusk water.toml -fba`, and the same for `-eli_analysis`, `-qtaim`, `-partition`, `-rgbi`, `-npa`, `-ibo` and
`-cobi`. Output files take the name of the `.toml` (`water.rgbi_log`, ...). An SCF that does not converge ends the
run with an error before any analysis starts; `-wfn` beside `-dusk` is refused for the first four.

## Contents

1. [Input, readers and format conversion](#1-input-readers-and-format-conversion)
2. [Scattering factors and `.tsc`/`.tscb` tables](#2-scattering-factors-and-tsctscb-tables)
3. [Partitioning, grids and basis](#3-partitioning-grids-and-basis)
4. [Multi-fragment and disorder workflows](#4-multi-fragment-and-disorder-workflows)
5. [Density, properties and cubes](#5-density-properties-and-cubes)
6. [Topology and basin analysis](#6-topology-and-basin-analysis)
7. [Bonding analysis](#7-bonding-analysis)
8. [RI density fitting, SALTED and interaction energies](#8-ri-density-fitting-salted-and-interaction-energies)
9. [X-ray constrained wavefunction fitting](#9-x-ray-constrained-wavefunction-fitting)
10. [Performance and hardware](#10-performance-and-hardware)
11. [Diagnostics, testing and developer flags](#11-diagnostics-testing-and-developer-flags)

---

## 1. Input, readers and format conversion

Almost every job starts by naming a wavefunction. The reader is chosen from the
file extension, and the formats are not interchangeable in capability: `.gbw`,
`.fchk` and `.molden` carry a contracted basis and are the only ones the
NBO-family tools can use, while `.wfn`/`.wfx` are primitive-only. Unoccupied
MOs are dropped on read for most jobs, which matters for Fukui functions (they
need the virtuals).

| Flag | Arguments | Meaning |
| --- | --- | --- |
| `-wfn <file>` | 1 | The wavefunction. `.gbw`, `.fchk`, `.molden`, `.wfn`, `.wfx`, `.xtb` (pTB), `.ffn`, `.xyz`; ORCA's natural orbitals `base.mdci.nat` (CCSD) and `base.mp2nat` (relaxed MP2), and an `orca_2json` export `base.json` of an AutoCI density (CCSD(T), MP2-MP4). See [Correlated densities](#correlated-densities-mp2-ccsd-ccsdt) and, for analysis of correlated input, [Correlated wavefunctions](Correlated-Wavefunctions.md). |
| `-xyz <file>` | 1 | Geometry only. With `-SALTED` this doubles as the wavefunction source. |
| `-cif <file>` | 1 | Crystal structure: cell, symmetry, atom labels. Switches cube evaluation onto the periodic path. |
| `-hkl <file>` | 1 | Reflection list to compute form factors for. |
| `-b <basis>` | 1 | Basis set name, needed when the input file does not carry one (`.ffn`, some `.fchk` paths). |
| `-d <dir>` | 1 | Directory the basis-set files are looked up in. |
| `-coef <file> [aux basis...]` | 1+ | Pre-computed density-fitting coefficient file (`.npy`) and the auxiliary basis set(s) it was fitted in, read as `-ri_fit` reads them (`auto_aux` when none is given). With `-ECP N`, or a wavefunction whose reader found ECPs, the coefficients are taken as the fit of the valence density: the table, the charge table and the `.tshb` add the mode-N core alike. |
| `-fchk <file>` | 1 | Write a Gaussian-format checkpoint file. With ECPs, `Charge` is the molecule's charge, `Nuclear charges` leaves out the core electrons and `ECP-RNFroz` holds them, as in Gaussian. |
| `-wfn_cif` | 0 | Write the basis set and the wavefunction as CIF loops. With `-gbw2wfn` or `-fchk` into `<wfn stem>.cif` beside the input; in a table run into `test.wfn_cif`, which also carries the form-factor table. `-tshb` then writes the table instead (log: `-tshb: the table is written instead, -cif needs the table`). |
| `-gbw2wfn` | 0 | Convert the `-wfn` wavefunction into `converted.wfn`, `occupied.wfn` and `converted.wfx`. |
| `-convert_to_47 <wfn>` | 1 + sub-options | Write an NBO `.47` archive from a contracted-basis wavefunction. |
| `-cube_convert <in> <out>` | 2 | Text `.cube` <-> binary `.cubeb`. The output format follows the extension of `<out>`. One-shot. |
| `-combine_mos <a> <b>` | 2 | Combine the MO sets of two wavefunctions; select with `-cmos1`/`-cmos2`. One-shot. |
| `-cmos1 <n> [n ...]` | 1+ | MO indices taken from the first wavefunction. |
| `-cmos2 <n> [n ...]` | 1+ | MO indices taken from the second. |

## 2. Scattering factors and `.tsc`/`.tscb` tables

The core job. Give `-wfn`, `-cif` and `-hkl` and NoSpherA2 partitions the
density, transforms each atomic piece over the reflection list and writes a
table. Output is binary `.tscb` by default; `-old_tsc` writes text `.tsc`.
The table is streamed in blocks of reflections so that peak memory stays bounded
— the block size only trades memory against nothing, so leave it alone unless
you are memory-constrained.

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-acc <0..4>` | 1 | `2` | Integration-grid accuracy. Higher is denser and slower. |
| `-mult <n>` | 1 | `0` | Spin multiplicity of the wavefunction. |
| `-charge <n>` | 1 | `0` | Total charge. |
| `-dmin <d>` | 1 | `99.0` (off) | Generate a full reflection sphere down to this resolution instead of reading `-hkl`. |
| `-hkl_min_max <h1 h2 k1 k2 l1 l2>` | 6 | `-100..100` each | Bound the generated index range. |
| `-old_tsc` | 0 | off | Write text `.tsc` instead of binary `.tscb`. |
| `-tshb` | 0 | off | With `-ri_fit` or `-SALTED`, write the fitted densities as `experimental.tshb` (Gaussians times real spherical harmonics, keyed like the table's scatterers, version 4) instead of the table; olex2.refine evaluates them analytically. One file per run: every `-mtc`/`-cmtc` part goes into it (an atom from the first part that has it, as in the table) Thakkar-filled atoms and the atoms of a part without orbitals (an `.xyz`) as Slater records in their fill charge, with the relativistic (heavier than Kr) or beyond-+1 ion differences as fitted Gaussians. With `-do_XCW` each lambda step writes `NA2_<lambda>.tshb` instead of its table: an RI fit of the converged density in the `-ri_fit` basis (AutoAux without it), restrained by `-multipole_moments` if given; it is another partition than the XCW table, R1 1.6e-3 to 3.4e-3 between the two on the P1 test. The table is written instead, with a `-tshb:` line giving the reason, for `-IAM`, a grid partition and `-cif`. |
| `-tsc_block <n>` | 1 | derived from `-mem` | Reflections per streamed block. `0` means hold the whole table in memory. |
| `-mem <MB>` | 1 | `1000.0` | Memory budget the block size is derived from. Half of it (else half of the memory the job can have) is DUSK's budget for `-dusk`, XCW and EQC; stored integrals, RI tensors and post-HF blocks beyond it are streamed from `dusk-<pid>-<n>.tmp` files in the working directory (deleted afterwards); XCW recomputes integrals beyond it instead. See [what each way costs](#memory-for-the-two-electron-integrals). The same half bounds the atomic overlap matrices behind the delocalization indices and the ring table of `-qtaim` (without `-mem` at least 512 MB): one triangle of orbitals per basin, 0.13 GB at 200 atoms in def2-SVP, whatever the number of threads; beyond it the tables are left out with a note. It is also what the slices of a SALTED prediction may take (without it 4 GiB, or half the free memory if less). |
| `-tsc_labels` | 0 | off | Key the table rows by atom label instead of atom ID. |
| `-tsc_labels <table> <cif> [out]` | 2-3 | `<table>.labels.tsc` | Rewrite an existing table's IDs into labels using the CIF. One-shot. |
| `-merge <a.tsc> <b.tsc> ...` | 2+ | | Merge tables into `combined.tscb` (`combined.tsc` with `-old_tsc` before it), matching the reflections by h k l. Only reflections that every table has are written; the output says how many were left out, with an example, and the merge stops when no reflection is common. `0 0 0` is kept only when all tables have it. The order may differ, and a Friedel mate stands in for a missing reflection unless the tables say `AD: TRUE`, which all or none must. The first file wins for an atom in several, with a warning. Given `.tshb` files instead, merges them into `combined.tshb`, the first file winning for an atom in several, as the table merge does; `-merge a.tshb b.tshb -cif x.cif [y.cif ...]` checks the result against every atom of the CIFs, and the header says `COVERAGE: complete` only when every input does and no CIF atom is missing, `partial` otherwise (always without `-cif`). One-shot. |
| `-merge_nocheck <a> <b> ...` | 2+ | | Merge by row position, without comparing h k l: every table needs the same reflections in the same order, and only their number is checked. Tables that differ in `AD:` give a warning, and the first file's flag is kept. Without a file, `-merge` and `-merge_nocheck` stop with an error. One-shot. |
| `-tscb <file>` | 1 | | Convert between `.tsc` and `.tscb` (the direction follows the input extension). Rejects any other extension with "Wrong file ending!". One-shot. |
| `-IAM` | 0 | off | Write spherical (independent-atom-model) form factors — the reference case. |
| `-ED` | 0 | off | Electron-diffraction scattering factors. Changes `-dmin` to `dmin/2 - 0.001` and ignores the index box. |
| `-twin <9 numbers>` | 9 | | A twin law as a 3x3 matrix, row-major. Repeat the flag for several laws. |
| `-pbc <n>` | 1 | `0` | Number (0 or more) of shells of neighbouring cells whose atoms (translated copies of those in the wavefunction) share in the Hirshfeld and Becke weights of the form-factor tables and XCW (`-partition` refuses it, property cubes ignore it); the molecular density itself gets no images. TFVC, MBIS and EMBIS stop with an error, and `-v`/`-all_charges` leave them out of the comparison. |
| `-group <n> [n ...]` | 1+ | | Atom group for the current fragment; `+n` marks a negated index. Olex2 emits this. |
| `-all_charges` | 0 | off | Print every atomic charge, not just a summary. |
| `-Anion <"Z Z ...">` | 1+ | | Elements to treat as anions when picking spherical references. |
| `-Cation <"Z Z ...">` | 1+ | | Elements to treat as cations. |
| `-ECP [0..3]` | 0-1 | `0` | ECP treatment. `1` = ORCA-style def2-ECP, `2` = xTB, `3` = pTB; `0` (also a bare `-ECP`) adds a Gaussian core shape. Also spelled `-ecp`, `-Ecp`. A pTB file (`.xtb`, `.stda`) declares its mode-3 cores without it; `-ECP 0` there would replace them with the Gaussian shape. The cubes (`-def`, `-HDEF`, `-esp`) take the cores of modes 1 to 3 too. |
| `-method <name>` | 1 | | Record the QM method used (goes into the table header). |
| `-refine [acc]` | 0-1 | `0.1` | Numerical integral accuracy for the refinement path. |
| `-dusk <file>` | 1 | | Also `-occ`, its old name. An occ-style input (`.toml`) that DUSK runs, or a wavefunction file. With `method = "mp2"` or `"ccsd"` the density is the correlated one (relaxed MP2, unrelaxed CCSD), not the SCF one; see [Correlated densities](#correlated-densities-mp2-ccsd-ccsdt) for methods and keys. `method = "casci"` / `"fci"` runs DUSK's determinant CI and writes `<stem>.molden` and `<stem>.ci_rdm2` (see below); `"cis"`, `"tda"`, `"tdhf"`, `"tddft"` write `<stem>.molden` and `<stem>.td_dens`. |

The `[scf]` keys the DUSK driver reads: `input` (the `.xyz`, beside the `.toml` when not found from the working
directory), `method` (`hf`/`rhf`, `uhf`, a functional by its libxc name or one of DUSK's aliases such as `pbe`, `b3lyp`,
`pbe0`, `r2scan`, `wb97x`, or `mp2`/`ccsd` below), `basis` (a set of the built-in library by its
full name, else DUSK's `<name>.gbs`, e.g. `aug-cc-pvtz`, `def2-svpd`, `def2-qzvppd`, or the path of your own Gaussian94 file;
an unknown name stops the run) and `df-basis` (from the built-in library; `df-basis` fits J,
and K goes by COSX or RI, see `jk`), `charge`, `multiplicity` (above 1 runs unrestricted), `threads`, `output` (`fchk`, `molden` or `json`,
written as `<stem>.owf.<ext>` beside the `.toml`; the list form `["fchk"]` of occ is read too), `dft_grid_max_angular` (`302`, picks DUSK's grid level) and `spherical` (`true` only).
`dft_grid_min_angular` and `dft_grid_radial_precision` are read and ignored; any other key stops the run, and so do ECP
atoms and `rohf`/`roks`. The iterations go to `NoSpherA2_OCC.log` (`<stem>.log` for a `-mtc` part).

### Memory for the two-electron integrals

`-dusk` (in `NoSpherA2.log`) and XCW (in `SCF.log`) print, before the first iteration, what the two-electron
integrals of this molecule and basis need and how long one Fock build takes for each way to keep them.
`-no_date` leaves the table out. For a 23-atom molecule in def2-TZVP with `-mem 6000`:

```
Two-electron integrals of 581 basis functions with 16 threads; 3000 MB for them, half of -mem
  kept                                           size / MB   -mem / MB   s / build
  in memory                                          48555       97111        1.35
  in a file on an NVMe SSD (3 GB/s)                  48555         any          18
  in a file on a SATA SSD (0.5 GB/s)                 48555         any          98
  nowhere, recomputed in every build                     0         any          16
  fitted with def2-universal-jkfit, in memory         1522        4376        0.69
This run: recomputed.
```

- **size** is memory for the rows "in memory" and disk space for the files; **-mem** is the smallest value at
  which that way is taken. Between those values more `-mem` does not make the builds faster. A range-separated
  hybrid needs a second set of about the same size, which the table does not count.
- **s / build** times the number of builds (10 to 40 for an SCF, 20 to 40 plus 10 to 100 per further lambda for
  XCW) is a rough run time. The recomputing time comes from a short test on this machine, the file times from the
  disk speeds named in the row. Expect a factor of 2 either way.
- A file only pays off where its row is below the recomputing one. `-dusk` measures that itself and
  recomputes if the disk is slower; XCW recomputes unless `save_eri` names a file.
- Fitting (`df_basis` for XCW, `df-basis` for `-dusk`) changes the total energy by about 1 mEh. If its
  integrals do not fit, it is much slower than the exact way: raise `-mem` to the value shown, or do not fit.

### Correlated densities: MP2, MP3, MP4, CCSD, CCSD(T)

`-dusk` with a correlated `method` runs DUSK's HF (RHF, or UHF for a multiplicity above 1) with exact integrals and then
the density of that method (`dusk/mp2.hpp`, `dusk/mpn.hpp`, `dusk/cc.hpp`, `dusk/local.hpp`); its natural orbitals go on
to the scattering factors like any other wavefunction, and `output = "fchk"` writes them with the correlated density as
`Total SCF Density` and the natural occupations in place of the orbital energies.

| `method` | density |
| --- | --- |
| `"mp2"` | relaxed MP2: MP2 Lagrangian with the Z-vector orbital response. |
| `"mp3"`, `"mp4(sdq)"`, `"mp4"` | unrelaxed MPn, the definition of ORCA's AutoCI `density unrelaxed`. |
| `"ccsd"` | unrelaxed CCSD from the Lambda equations; `ccsd_density = "relaxed"` the orbital-relaxed one; `ccsd_local = true` local CCSD (closed shell). |
| `"ccsd(t)"` | unrelaxed CCSD(T): the derivative of the orbital-invariant (semicanonical) (T) at fixed orbitals, with its occupied-occupied and virtual-virtual blocks, the density of ORCA's AutoCI and of PySCF `ccsd_t_rdm_slow` with `for_grad=True` (DUSK issue #46). `ccsd_density = "relaxed"` the orbital-relaxed one. |
| `"casci"` | DUSK's determinant CASCI on the RHF orbitals (`dusk/ci.hpp`: Knowles-Handy/Olsen strings, Davidson); `[scf]` keys `ci_active_orbitals`, `ci_active_electrons` (required), `ci_virtuals` (`canonical`, or `valence`: valence virtual orbitals first, the antibonding partners of the bonds; see [Correlated wavefunctions](Correlated-Wavefunctions.md#3-dusk-inside-nosphera2--dusk)), `ci_internal` (default (N - active electrons)/2), `ci_roots` (1), `ci_root` (0, the root whose density is used), `ci_multiplicity` (1; 2S + 1 of the roots kept, roots of other spin are dropped by their <S^2>), `ci_tol` (1e-10, the residual of every root), `ci_max_memory_mb` (default `-mem`). Writes `<stem>.molden` (natural orbitals) and `<stem>.ci_rdm2` (that root's active 1- and 2-RDM) beside the toml; `-fba` / `-eli_family` on the molden read the 2-RDM. |
| `"fci"` | the same over every orbital, no internal ones. |
| `"cis"`, `"tdhf"` | DUSK's CIS (TDA) or TDHF (RPA) on the RHF orbitals, or on UHF/UKS ones with `multiplicity` != 1 (`dusk/tddft.hpp`; the natural orbitals are then per spin, and `td_triplet` is refused); `[scf]` keys `td_roots` (5), `td_root` (0, the root whose density is used), `td_triplet` (false), `td_solver` (`auto`: the dense matrices up to 200 occupied-virtual pairs, else Davidson on products; `dense`, `davidson` force one), `td_relaxed` (false; true: the relaxed Z-vector density of a singlet root becomes the wavefunction). A `df-basis` takes the response's Coulomb products by RI. Writes `<stem>.molden` (natural orbitals of the density used) and `<stem>.td_dens` beside the toml: the root's AO transition density, the difference density used (relaxed with `td_relaxed`) and the ground-state density, in DUSK's (BITE's) AO order, with the natural orbitals in that order. |
| `"tda"`, `"tddft"` | TDA or full RPA on the SCF (RKS, or UKS for `multiplicity` != 1) of `td_functional` (default `hf`): LDA, GGA, global and range-separated hybrids and meta-GGAs under DUSK's names (libxc's where DUSK has no alias, e.g. `hyb_gga_xc_cam_b3lyp`), the xc kernel from libxc on the toml's DFT grid (meta-GGAs by finite differences). Same keys. The density is unrelaxed unless `td_relaxed`. |

`"ri-mp2"` (or `"df-mp2"`) is DUSK's RI-MP2: the MP2 energy and relaxed density with the MP2 integrals fitted in the
`df-basis` (required, an RI/C set such as `def2-svp-rifit`), RHF or UHF; the SCF and the Z-vector stay exact.
`"df-ccsd"` / `"ri-ccsd"` (or `"ccsd"` with `ccsd_backend = "df"`) is DUSK's DF-CCSD, every correlation integral fitted
in the `df-basis` or, without one, DUSK's AutoAux; unrelaxed and canonical only, RHF or UHF, the SCF exact.
Double hybrids (`b2plyp`, `b2gp-plyp`, `mpw2plyp`, `dsd-pbep86`, `pwpb95`, ...) give DUSK's relaxed double-hybrid density
(MP2 Lagrangian and Kohn-Sham Z-vector, RKS or UKS) and the double-hybrid energy; with a `df-basis` (or a `ri-`/`df-` name,
which then needs one) the MP2 part is RI-MP2, the SCF part stays exact; plain `"mp2"` stays canonical with a `df-basis`
(as in ORCA), and the log of both names the MP2 part (`MP2 part: RI, fitting basis <name>` or `MP2 part: canonical`).
A double hybrid's default frozen core is DUSK's chemical core (as `dusk_cli` and PySCF), not the table below: its energies differ
for Li/Be, Na/Mg, Sc-Zn, Y-Cd, every element from In on and ECP atoms.
SCS/SOS-MP2, local CCSD on an open shell and the other density-fitted correlation (`df-`/`ri-` prefixes of CC(T) and MPn,
DF-CCSD relaxed or local) are refused; for the other correlated methods a `df-basis` is ignored. The CCSD(T) density and every relaxed CC density take
DUSK's full spin-orbital equations, which need two (2 nmo)^4 arrays (25 GB at nmo = 100).

The CI and `td_triplet` need `multiplicity = 1` (closed-shell reference); the CI runs on exact integrals and
takes at most 63 active orbitals.

A basis with an effective core potential (def2 on Rb-Rn) takes the ECP of DUSK's basis file of the same name; its core
electrons are the atoms' ECP cores in the wavefunction, as `-ECP 1` declares them for a read file.

**`[scf]` keys**:

| Key | Default | Meaning |
| --- | --- | --- |
| `ccsd_frozen_core` | `-1` | `-1` chemical core (1s for Li-Ne, [Ne] for Na-Ar, [Ar]3d beyond; double hybrids: DUSK's) less the orbitals an ECP replaces, `0` all electrons, `n` the n lowest occupied per spin. At least one occupied orbital stays correlated. |
| `ccsd_backend` | `exact` | `df`: DF-CCSD (`method = "ccsd"`), as `"df-ccsd"`. |
| `ccsd_max_memory_gb` | | read and ignored. |
| `ccsd_tol` | DUSK's `1e-10` | CCSD and Lambda convergence: largest element of the amplitude residual. |
| `ccsd_density` | `unrelaxed` | `relaxed`: the orbital-relaxed CCSD or CCSD(T) density, whose dipole is the finite-field derivative of the energy. |
| `ccsd_local` | `false` | `true`: local CCSD in clusters of local natural orbitals (`method = "ccsd"`, closed shell); with `lno_threshold = 0` it is canonical CCSD. |
| `lno_threshold` | DUSK's `1e-6` | local CCSD: local natural orbitals with occupation below it are dropped. |
| `guess` | `auto` | `auto`: start the SCF from the orbitals of the previous HAR cycle's `<stem>.owf.fchk` where it fits (same basis, atoms and electrons), else from SAD; `sad`: always SAD. |
| `task` | `energy` | `opt`: minimise the SCF energy over the nuclear positions first (DUSK's RFO optimiser in redundant internals); writes `<stem>.opt.xyz` and `<stem>.opt_traj.xyz`, and the density is the one of the final geometry. `freq`: harmonic frequencies and RRHO thermochemistry at the geometry (log, and the normal modes in `<stem>.freq.molden`). The log also lists the [relaxed force constant](#relaxed-force-constants) of every bond. `opt+freq`: both. `path`, `saddle`, `ts`, `explore`, `scan`: [reaction paths, transition states and relaxed scans](#reaction-paths-transition-states-and-relaxed-scans). HF and DFT only. |
| `bonds` | from the distances | `method = "uff"` only: `"1-2:1, 2-3:1.5"`, atoms from 1 and the order of every bond (1.5 aromatic); see [below](#uff-a-force-field-for-a-drawn-molecule). |
| `opt_convergence` | `normal` | `normal`, `tight` or `loose` (geomeTRIC's GAU sets). |
| `opt_max_steps` | `100` | Energy and gradient evaluations of the optimisation; not converged within them stops the run. |
| `freq_method` | `auto` | `analytic`: DUSK's analytic Hessian (RHF/UHF, LDA/GGA/hybrid RKS/UKS); `fd`: central differences of gradients; `auto`: analytic where DUSK has it; with `solvent`, `jk = "cosx"` or `relativistic = "x2c"`, and where DUSK refuses the analytic Hessian, differences with the SCF converged as for `fd`. With DFT the analytic Hessian keeps the grid fixed, which would hold atoms with tight functions (As to Kr, 3d metals) in place; NoSpherA2 takes that out (H<sub>AA</sub> = -Σ H<sub>AB</sub>) and logs how much it was. What remains is 2 cm<sup>-1</sup> on average against `fd`, up to 20 cm<sup>-1</sup> for very soft bends (CaF<sub>2</sub>). |
| `freq_temperature` | `298.15` | Temperature of the thermochemistry, K (pressure 1 atm). |
| `dispersion` | `none` | `d3bj`, `d3zero` (DUSK's D3, two-body) or `d4` (DUSK's D4) with the published parameters of `method` (HF, a functional or a double hybrid; an unknown one stops the run). Logged as `E(dispersion D3BJ) = ...`; not part of the SCF energy and the wavefunction. Both are added to the energy, gradient and Hessian of every task that moves the atoms (`opt`, `freq`, `scan`, the searches). Refused for correlated, CI and TD methods. |
| `solvent` | none | Implicit solvent (DUSK's PCM): a name DUSK knows (`water`, `acetonitrile`, `dmso`, ...; an unknown one lists them) or a dielectric constant. The reaction field is in the SCF energy, Fock matrix and gradient; its energy is logged as `E(solvation) = ...`. Refused for correlated methods (double hybrids included) and CI; frequencies with a solvent go by finite differences (`freq_method = "analytic"` is refused). |
| `solvent_model` | `cpcm` | `cpcm`, `iefpcm` or `cosmo`; needs `solvent`. |
| `relativistic` | `none` | `x2c`: spin-free one-electron X2C (sfX2C-1e). All-electron bases only (an ECP basis is refused). `task = "opt"` takes DUSK's gradient with its finite-difference X2C term; frequencies go by differences of gradients (`freq_method = "analytic"` is refused). |
| `jk` | `auto` | How J and K are made. `auto`: `cosx` for an energy run of HF or a functional with a `df-basis`; `ri` for `task = "opt"` / `"freq"` and TDDFT with a `df-basis`; else `exact`. `ri`: both fitted in the `df-basis`; faster than `cosx` below about 100 atoms, total energies 0.1 to 3 mEh apart. `exact`: four-index integrals, the `df-basis` is not used. `cosx`: semi-numerical (COSX) exchange in the SCF; with `df-basis` J by RI-J. A functional without exact exchange runs as with `ri`. HF and SCF functionals only. For `task = "opt"` / `"freq"` without the overlap fit (which has no gradient); frequencies by differences of gradients (`freq_method = "analytic"` is refused). |
| `nosym` | `false` | `true`: do not use the symmetry of the molecule. By default a closed-shell energy run of HF or a functional without transition metals uses it from 4 operations on (atoms are moved by at most 1e-4 bohr) and takes 40 to 95 % of the time. The grids are turned with the symmetry, so energies differ from a run without it by the grid error: some 1e-5 Eh for a functional, some 1e-4 Eh for HF with COSX, as much as from turning the molecule. |
| `cosx_grid` | `1`; `2` for opt/freq | COSX grid level 1..5 (DUSK's DFT grid levels); needs COSX exchange (`jk`), at least 2 for opt/freq. |

**Densities from ORCA** (all read with `-wfn`; CASSCF, full CI, PySCF molden files, Gaussian and what each analysis means on them: [Correlated wavefunctions](Correlated-Wavefunctions.md)):

- CCSD: `! CCSD NoRI` with `%mdci Density Unrelaxed NatOrbs true end` writes `base.mdci.nat`. MDCI's CCSD(T) run writes
  the *CCSD* density (no (T)); the log says so when `base.property.txt` lies beside the file.
- relaxed MP2: `! MP2 NoRI` with `%mp2 Density Relaxed NatOrbs true end` writes `base.mp2nat`.
- CCSD(T) (and MP2, MP3, MP4, unrelaxed): AutoCI, `! AUTOCI-CCSD(T) NoRI KeepDens` with `%autoci density unrelaxed end`
  (on Windows AutoCI is a separate download, `Orca6.1.0.Win64_autoci*.zip`, unpacked into the ORCA folder), then
  `orca_2json base.gbw` with `base.json.conf` = `{"MOCoefficients": true, "Densities": ["autocipur"]}` and `-wfn base.json`.
- Unrelaxed MP-n densities (ORCA's) are poor for scattering factors: on water they close only a third to a half of the HF to
  CCSD(T) difference (max |Δf| on O against CCSD(T): HF 2.2e-2, MP2 1.5e-2, MP4 1.2e-2, CCSD 1.4e-3 e). Use the
  relaxed MP2 density, CCSD or CCSD(T).

### UFF: a force field for a drawn molecule

`method = "uff"` with `task = "opt"` cleans up a rough structure in well under a second, before a quantum-chemical optimisation: DUSK's
optimiser on the Universal Force Field (Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024; H to Lr, no charges). DUSK's `docs/geomopt.md`, "UFF", has the
atom types and the differences to RDKit.

```toml
[scf]
task = "opt"
method = "uff"
input = "drawn.xyz"
bonds = "1-2:2, 1-3:1, 1-4:1"
```

It writes `<stem>.opt.xyz` and `<stem>.opt_traj.xyz`, and nothing else: there is no wavefunction, no table, and the run ends there. `basis`, `df-basis`,
`charge`, `multiplicity` and `output` are read and ignored; `opt_convergence` (default: 1e-5 hartree, 1e-3 hartree/bohr), `opt_max_steps` (2000) and
`threads` hold; every other key is refused. Give `bonds` for a drawing: without them bonds and orders come from the distances. The energy compares geometries of one
molecule with the same bonds only. A flat drawing or atoms on top of each other are no problem; which enantiomer comes out of a flat
drawing is left to chance (the same one in every run).

### Relaxed force constants

`task = "freq"` ends with the relaxed force constant of every bond, the inverse of its compliance constant (Brandhorst and
Grunenberg, Chem. Soc. Rev. 37 (2008) 1558; Cremer's local stretching force constant is the same number). It is the
curvature along the bond with every other coordinate relaxed, so it depends on no choice of internal coordinates. In mdyn/Å at
PBE0/def2-SVP: C-C 4.5 (ethane), 6.9 (benzene), 10.2 (ethene), 17.7 (ethyne); with def2-TZVP HCl 5.19 (from experiment 5.16), HBr 4.17 (4.12), Br<sub>2</sub> 2.63 (2.46), I<sub>2</sub> 1.91 (1.72). X-H...N/O/F contacts below 2.5 Å are listed too (water dimer 0.22).
The number means something at a minimum only: optimise with the same method (`opt+freq`), or the log warns. In a small ring or a
chelate the other bonds hold the atoms as well, and the constant is too large for the bond alone (S-S across the ring of S<sub>2</sub>N<sub>2</sub>: 4.4 at an ICOBI of 0.22). Over 926 bonds
of 339 molecules the constant follows the ICOHP (rank correlation 0.88) much better than any bond order (0.34 to 0.50): heavy, long bonds of order one are soft
(Na<sub>2</sub> 0.16).

### Reaction paths, transition states and relaxed scans

`task = "path"`, `"saddle"`, `"ts"`, `"explore"` and `"scan"` hand the SCF of the toml to DUSK's searches (HF and DFT with a gradient, so no
double hybrid; D3, D4, `solvent`, `x2c`, `jk` and an ECP work as for `opt`). The keys have the names of `dusk_cli`; how the searches work and
what they miss is in DUSK's `docs/reaction-path.md`.

| `task` | What it does | Keys |
| --- | --- | --- |
| `path` | the way from `input` to `xyz_end`: minima, transition states, barrier, images | `xyz_end` (required), `path_*` |
| `ts` | uphill from the minimum `input` in every direction that suggests itself | `ts_*`, `saddle_along`, `path_*` |
| `explore` | both: the network of minima and transition states around `input`, with `xyz_end` also the routes between the two | `xyz_end`, `explore_depth`, `ts_*`, `saddle_along`, `path_*` |
| `saddle` | from a guess of one transition state, or from a minimum along named coordinates | `saddle_from`, `saddle_along`, `path_*` |
| `scan` | the energy along a bond, an angle or a dihedral, all else minimised | `scan_*`, `opt_max_steps` (of each point) |

```toml
[scf]
input = "a.xyz"
method = "pbe"
basis = "def2-svp"
df-basis = "def2-universal-jkfit"
task = "path"
xyz_end = "b.xyz"      # the same atoms in the same order
path_workers = 4
```

| Key | Default | Meaning |
| --- | --- | --- |
| `xyz_end` | | The structure at the other end, its atoms in the order of `input`; relative to the toml. |
| `path_workers` | `1` | Energies and gradients computed at the same time; `threads` and the memory are shared among them. The result depends slightly on their number: it decides how many points a round computes. |
| `path_explore` | `1`; `2` for `ts`, `explore` | Starting paths; the softest modes followed uphill. |
| `path_detour`, `path_seed` | `1.5`, `1` | Displacement (bohr) and random numbers of the starting paths after the first (`path`, `explore`). |
| `path_start` | | The first starting path: an xyz file of 3 or more structures, the atoms in the order of `input`, relative to the toml (`path`). |
| `path_images`, `path_error` | `11`, `1e-3` | Images of a path; how sure the model has to be of each, hartree (`path`, `explore`). |
| `path_relax` | `false` | Minimise every image across the path, for computed energies in place of the model's (`path`). |
| `path_optimize_ends` | `true` | Minimise the two structures first (`path`, `explore`). |
| `path_max_evaluations` | `1500`; `ts` `4000`; `explore` `20000` | Energies and gradients after which the search ends. |
| `path_max_minima` | `8`; `ts` `40`; `explore` `200` | The same for minima. |
| `path_rough` | `true` | A functional is searched on DFT grid level 1 and what is shown refined with the settings of the toml. |
| `path_external` | | A command line: this program gives the energies and forces of the search, a machine-learned potential for example (DUSK's `tools/dusk_forces.py` for MACE and ASE calculators); minima, transition states, barriers and frequencies of the result are computed with the settings of the toml. The program runs with your rights: do not run a toml of unknown origin that has this key. |
| `path_frequencies` | `true` | Frequencies and free energies (`freq_temperature`) of the transition states shown and of the minima beside them. |
| `ts_max_barrier` | `60` | kcal/mol above the start; higher transition states are not looked for (`ts`, `explore`). |
| `ts_directions` | `16` | Pairs of atoms pushed together, besides every rotation about a bond (`ts`, `explore`). |
| `ts_trivial` | `false` | `true`: also show methyl rotations and other exchanges of equivalent atoms below 10 kcal/mol (`ts`, `explore`). |
| `explore_depth` | `1` | Minima so many steps away from the structures given are left uphill too. |
| `saddle_from` | `guess` | `input` is a `guess` of a transition state, or a `minimum` to climb from (`saddle`). |
| `saddle_along` | | Coordinates the reaction changes, 2 to 4 atom numbers from 1 each: `"1,7"`, `"1,7/3,7"`. |
| `scan_atoms` | | `"1,2"` a bond, `"1,2,3"` an angle, `"1,2,3,4"` a dihedral; atoms from 1. |
| `scan_from`, `scan_to` | | Angstrom or degrees; both required. |
| `scan_points` | `11` | Points with both ends. |
| `scan_relax` | `true` | `false`: nothing is minimised, one energy per point. The part beyond the bond, angle or dihedral moves as a whole; in a ring and for an inversion (ammonia: H,N,H,H, planar at 180) the bond lengths stay. |
| `scan_back` | `false` | Also back from the end, the lower energy of each point kept. |

`opt_convergence` holds for the minima and transition states. The SCF converges tightly in all of these tasks. A key of another task is refused.

A search writes `<stem>.path.json` (everything: format `dusk-path-1`), `<stem>.path.xyz` (images), `<stem>.ts.xyz` (transition states) and the normal modes in
`<stem>.min<k>.freq.molden` and `<stem>.ts<k>.freq.molden`; a scan `<stem>.scan.json` (`dusk-scan-1`) and `<stem>.scan.xyz`, all beside the toml. The log
has the table of transition states (barrier and reaction energy, the free ones, imaginary frequency, bonds formed and broken) and the routes; `NoSpherA2_OCC.log` gets a line
`path: ...` or `scan: ...` after every energy. The wavefunction (`output`, and what other options work with) is the one of the highest transition state of the best route (`path`,
`explore`), of the lowest transition state found (`ts`, `saddle`, `explore` without `xyz_end`) or of the last point of the scan; the log names it.

A `ts` run that finds nothing, or whose transition states all turn out trivial or above `ts_max_barrier` in the refinement, stops with an error; what it found is in
`<stem>.path.json`. A scan that fails at a point (an SCF that does not converge, for example) stops as well and leaves the points before it in `<stem>.scan.json` and
`<stem>.scan.xyz`; with `scan_back` these are the points of the way out only.

## 3. Partitioning, grids and basis

How the molecular density is divided among atoms. This is the single choice that
most changes the resulting form factors. `PartitionType` is one of `Becke`,
`TFVC`, `Hirshfeld`, `RI`, `MBIS`, `EMBIS`; **Hirshfeld is the default** and is
what the NoSpherA2 paper describes.

| Flag | Arguments | Meaning |
| --- | --- | --- |
| `-hirsh` | 0 | Hirshfeld partitioning (the default; the flag is for being explicit). |
| `-becke` | 0 | Becke fuzzy-cell partitioning. Also `-Becke`, `-BECKE`. |
| `-tfvc` | 0 | Topological fuzzy Voronoi cells. Also `-TFVC`. |
| `-mbis` | 0 | Minimal-basis iterative stockholder. Also `-MBIS`. |
| `-embis` | 0 | Extended MBIS. Also `-EMBIS`. MBIS and EMBIS take their exponentials four at a time (`exp_kernel`, within 1 ulp of the CRT; sucrose charges and tsc identical to print precision); `-tune NOS_EXP_CRT` uses the CRT `exp` instead. |
| `-ri_fit <basis...>` | 1+ | RI partitioning: fit the density in an auxiliary basis and partition the fit. See [section 8](#8-ri-density-fitting-salted-and-interaction-energies). Also `-RI_FIT`. |
| `-sfac_diffuse <a> <b> <c> <cif> <wfn> <dmin>` | 6 | Diffuse-scattering form factors at steps of `a`, `b`, `c` in h, k, l (0 generates only the plane with that index 0, e.g. hk0; its symmetry and twin images are written too), with the ECP core and, under `-ED`, as electron form factors. `dmin` is taken as given (`-ED` does not halve it here); the list reaches to `0.9 dmin`. A negative step or an empty list stops the run. One-shot: `-ED`, `-ECP`, `-acc`, `-cpus` and `-twin` must stand before it. |
| `-atom_sfac <wfn1> <wfn2>` | 2 | Compare the form factors of one atom between two wavefunctions. |
| `-spherical_atoms` | 0 | Write the tabulated spherical atomic densities. One-shot. |

## 4. Multi-fragment and disorder workflows

For a structure that needs more than one wavefunction: disorder parts,
independent molecules, or a mixed treatment where some fragments are aspherical
and others IAM.

`-mtc` and `-cmtc` do **not** use the separate `-group` flag. Each takes
alternating tokens of its own and keeps reading until the next token that begins
with `-`:

* `-mtc <wfn> <parts> <wfn> <parts> ...`
* `-cmtc <wfn> <cif> <parts> <wfn> <cif> <parts> ...`

`<parts>` is a **single token** listing the CIF disorder parts that wavefunction
covers, separated by a comma or a dot — so `0.1` means parts 0 **and** 1, not
"part 0.1". Part 0 is every atom whose `_atom_site_disorder_group` is absent or
unreadable, i.e. the ordered backbone, which is why a disorder job is normally
`0.1` and `0.2` rather than `1` and `2`. The numbers are matched against that
CIF field directly.

| Flag | Arguments | Meaning |
| --- | --- | --- |
| `-mtc <wfn> <parts> ...` | 2 per fragment | Multi-tsc mode: several wavefunctions, each with the parts it covers. |
| `-cmtc <wfn> <cif> <parts> ...` | 3 per fragment | As `-mtc`, each fragment bringing its own CIF. |
| `-mtc_mult <n> [n ...]` | 1+ | Per-fragment multiplicities, in `-mtc` order. |
| `-mtc_charge <n> [n ...]` | 1+ | Per-fragment charges. |
| `-mtc_ECP <n> [n ...]` | 1+ | Per-fragment ECP modes. |

Disorder tables are keyed by atom ID, not by label — see
[Troubleshooting](Troubleshooting.md#disorder-tables-are-keyed-by-atom-id).

## 5. Density, properties and cubes

Point-wise fields on a grid. The grid is a box around the molecule: `-radius`
sets how far past the outermost atom it extends and every point further than
that from *any* atom is set to zero; `-resolution` is the spacing. Each property
is a separate flag and several can be written in one run.

With `-cif` the grid is the unit cell and lattice-translated copies of the
molecule within `-radius` count too: their densities, gradients and kinetic
energy densities are summed first, and ELF, ELI-D and RDG are formed once
from the sums. Symmetry-related molecules are only there if the wavefunction
holds them.

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-resolution <d>` | 1 | `0.1` | Grid spacing. |
| `-radius <r>` | 1 | `2.0` | Grid extent past the atoms; also the hard cut-off radius. |
| `-rho [wfn]` | 0-1 | off | Electron density cube. `<wfn>` or `-wfn`, as for every cube flag below. |
| `-lap [wfn]` | 0-1 | off | Laplacian of the density. |
| `-eli [wfn]` | 0-1 | off | ELI-D cube. |
| `-eli_spin [wfn]` | 0-1 | off | Spin-resolved ELI-D cubes from one pass: `<stem>_eli_aa.cube`, `_eli_bb.cube`, `_eli_triplet.cube` (aa only for a closed shell, which equals `-eli`); 0 where a spin channel has no density. `scripts/vmd/eli_spin.py` turns them into a VMD scene. |
| `-elf [wfn]` | 0-1 | off | Electron localisation function of Becke and Edgecombe, 1 / (1 + chi^2), `<stem>_elf.cube`; 0.5 is the uniform electron gas. Closed shell: chi = D / D0 with D = G - \|grad rho\|^2 / (8 rho) and D0 = 3/10 (3 pi^2)^(2/3) rho^(5/3). Open shell: chi = (D_a + D_b) / (D0_a + D0_b) with D_s = G_s - \|grad rho_s\|^2 / (8 rho_s) and D0_s = 3/10 (6 pi^2)^(2/3) rho_s^(5/3), which is the closed-shell form where rho_a = rho_b. Fractional occupations (natural orbitals) carry no spins and take the closed-shell form. |
| `-ked [wfn]` | 0-1 | off | Kinetic energy density G = 1/2 sum n_i \|grad phi_i\|^2 (positive definite, Eh/bohr^3), `<stem>_ked.cube`. Its integral is the kinetic energy. Needs orbitals, as `-ped`, `-ted` and `-lol` do: skipped on a `-SALTED`/`-ri_fit` density. |
| `-ped [wfn]` | 0-1 | off | Potential energy density V = lap(rho)/4 - 2G (local virial theorem), `<stem>_ped.cube`. |
| `-ted [wfn]` | 0-1 | off | Total energy density H = G + V, `<stem>_ted.cube`; negative where the interaction is shared (covalent). |
| `-lol [wfn]` | 0-1 | off | Localized orbital locator t / (1 + t), t = D0 / G with D0 = 3/10 (3 pi^2)^(2/3) rho^(5/3), `<stem>_lol.cube`; 0.5 is the uniform electron gas, 0 where there is no density. Closed-shell formula on the total density: for an open-shell wavefunction this is not the spin-resolved LOL. |
| `-esp [wfn]` | 0-1 | off | Electrostatic potential. |
| `-rdg [wfn]` | 0-1 | off | Reduced density gradient (NCI). |
| `-def [wfn]` | 0-1 | off | Static deformation density. Also `-DEF`. With ECPs the free atoms (here and in `-HDEF`) are counted without the core electrons; a core size without a Thakkar density (36 or 54 electrons outside `-ECP 2`, for example) stays in them, with a warning. An xTB `.molden` needs `-ECP 2`. |
| `-HDEF [wfn]` | 0-1 | off | Hirshfeld deformation density. Also `-hdef`. |
| `-MO <n>\|all` | 1 | | One molecular orbital, or every one. Repeat for several. |
| `-ibo_cube <list>` | 1 | | Runs `-ibo` and writes `<wfn>_IBO_<n>.cube` for the IBOs in `<list>`: the numbers `-ibo` prints, `all`, or `C2:C3` (every bond-like IBO between atoms 2 and 3, labels 1-based, element optional), comma-separated, e.g. `6,C2:C3`. Same grid as `-MO`. |
| `-s_rho [wfn]` | 0-1 | off | Spin density rho_a - rho_b, `<stem>_s_rho.cube`. A singly occupied orbital of a restricted open shell counts as alpha, a doubly occupied one cancels, so a closed shell gives 0. Natural orbitals with fractional occupations carry no spins: the cube is 0 and the log says so. |
| `-fukui [wfn]` | 0-1 | off | Fukui function. Also `-Fukui`. Needs the virtual orbitals of an HF or DFT calculation; natural orbitals and smeared occupations have no HOMO and LUMO, so the Fukui functions are skipped with a warning. |
| `-esp_isosurface [v]` | 0-1 | `0.002` when bare, else off | ESP mapped onto a density isosurface at value `v`. |
| `-esp_farfield <r>` | 1 | `0` (exact) | ESP of a fitted density (`-SALTED`/`-ri_fit`), on the `-esp` cube and the `-esp_isosurface` faces: exact shells within `r` bohr of each point, every farther atom as its net point charge. Makes both affordable for macromolecules; the error is the excluded atoms' dipole tails. |
| `-hirshfeld_surface <asu.xyz> <pack.xyz>` | 2 | | Hirshfeld surface of the asymmetric unit against its packing environment. Writes `.obj` and `Hirshfeld_surface.dat`. |
| `-cubeb` | 0 | off | Write cubes in the binary `.cubeb` format. |
| `-cube <file>` | 1 | | Read a density cube instead of computing one. Also `-cube_density`. |
| `-rho_cube [wfn]` | 0-1 | | Density cube for `<wfn>` or `-wfn` and nothing else. Set `-radius`/`-resolution` **before** this flag. One-shot. |
| `-density_difference <wfn2>` | 1 | | Subtract the density of a second wavefunction from the first. Writes `<stem1>_rho.cube`, `<stem2>_rho.cube` (`<stem2>_2_rho.cube` if both files have the same name) and `<stem2>_diff.cube`. |
| `-atom_dens <wfn> [alpha_MOs] [beta_MOs]` | 1-3 | | Spherically averaged atomic density; MO lists are comma-separated. One-shot. |
| `-atom_dens_diff <wfn1> <wfn2>` | 2 | | Difference of two spherically averaged densities. One-shot. |
| `-spherical_aver_fukui <wfn1> <wfn2>` | 2 | | Radial Fukui profile to `fukui_averaged_density_wfn.dat`. |
| `-spherical_aver_hirsh <...>` | | | Radial Hirshfeld-weight profile. |
| `-rho_at_points <points>` | 1 | | Density at explicit points; the file holds a count then `x y z` per line **in bohr**, output goes to `<points>.rho`. Needs `-wfn` first. One-shot. |
| `-calc_dens_1D [a1] [a2] [n] [pad]` | 0-4 | `0 1 1000 2.0` | Density along the line between two atoms, which goes on past each of them by `pad` bohr (the points in the files are in bohr too). Needs `-wfn` and `-ri_fit` first. One-shot. |
| `-dipole_moments` | 0 | | Hirshfeld moment of the electrons of each atom, the integral of `+rho_A * (r - R_A)`, in `e*bohr`. The electric dipole has the opposite sign, and there is no molecular total. One-shot, output goes to the log. |
| `-polarizabilities <7 wfn files>` | 7 | | Polarisability from seven finite-field wavefunctions. |
| `-e_field <F>` | 1 | `0.005` | Field strength used by the finite-field jobs. |
| `-laplacian_bonds [wfn]` | 0-1 | | Laplacian profiles along each bond of `<wfn>` or `-wfn`. One-shot. |
| `-laplacian_bond_paths [wfn]` | 0-1 | | `<wfn>` or `-wfn`. rho and Laplacian along the traced QTAIM bond paths (bond critical point uphill to both nuclei), one `<wfn>_bond_path_<a>_<b>.dat` per bond point; logs BPL and GPL. One-shot. |
| `-fukui_analysis [wfn]` | 0-1 | | Condensed Fukui indices of `<wfn>` or `-wfn`, printed to the console. HF or DFT orbitals only, as for `-fukui`. |
| `-promol_nci <f1.xyz> <f2.xyz> [f3.xyz ...] [rcut1] [rcut2] [rho_max] [rdg_max] [colour_max]` | 2+ | `0.95 0.75 0.5 1.0 0.015` | Intermolecular NCI from promolecular densities of two or more fragments. |
| `-promol_nci_single_thread` | 0 | off | Serialise the promolecular NCI loop. |
| `-fractal <cube>` | 1 | | Fractal-dimension analysis of a cube. |
| `-get_g` | 0 | off | Enable the reciprocal-space g calculation (diagnostics). Not the kinetic energy density: that is `-ked`. |
| `-ewal_sum <cube> [k_max] [alpha]` | 1-3 | | Ewald sum over a residual-density cube. One-shot. |
| `-draw_orbits <l,m[,res[,radius]]>` | 1 | `res 0.025`, `radius 3.5` | Cube of a single real spherical harmonic. One-shot. |
| `-spherical_harmonic` | 0 | | Self-test of the spherical-harmonic code. One-shot. |

## 6. Topology and basin analysis

Integration rather than plotting. `-topology` finds every critical point of the
density from the analytic Hessian and checks the set with the Poincare-Hopf
relation. `-eli_analysis` does the real work: it locates QTAIM and ELI-D basins,
integrates them, and reports charges, basin populations and localisation /
delocalisation indices (LI/DI).

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-topology [wfn]` | 0-1 | | `<wfn>` or `-wfn`. Every critical point of rho — nuclear, bond, ring, cage — with the Poincare-Hopf check, and at each the energy densities G, V = lap(rho)/4 - 2G, H = G + V, \|V\|/G and H/rho (a.u.), for a bond point also Espinosa's E = V/2 in Eh and kJ/mol (an estimate for closed-shell contacts such as hydrogen bonds, not a bond energy of a covalent bond). Console output, and `<stem>.topology.json` beside the wavefunction: `atoms` (`label`, `Z`, `position`), `critical_points` (`index`, `type` attractor/bond/ring/cage/degenerate, `signature`, `seed`, `nna`, `position`, `rho`, `laplacian`, `gradient_norm`, `eigenvalues`, `nearest_atom`, `nearest_atom_distance`, `G`, `V`, `H`, `V_over_G`, `H_over_rho`; a bond point adds `ellipticity`, `atoms` (its two nearest nuclei), `E_espinosa_hartree`, `E_espinosa_kJ_mol` and the traced bond path `path`: `atoms` it links, null for an end at a non-nuclear attractor, `length`, `geometric_length`, `gaps` (how far each end stops from its nucleus, 0 unless the maximum lies more than 0.3 bohr off it, as at an ECP atom), `points`), `counts`, `poincare_hopf` and `complete`; lengths in bohr. `-eli_analysis`, `-qtaim` and `-fba` write the same file for the points they list. One-shot. |
| `-eli_analysis [wfn] [<resolution> <radius>]` | 0-3 | `0.05` / `3.0` | QTAIM + ELI-D basins of `<wfn>` or `-wfn`, populations, LI/DI, the [indices of every ring](#aromaticity-of-rings) and the [potential, field and field gradient](#electrostatic-potential-and-field-gradient) at nuclei and bond critical points. Without `<wfn>` a number that names no file is the resolution. Sets `-resolution` and `-radius`, overwriting ones written before it. |
| `-eli_contributions` | 0 | off (on in `-fba`) | With `-eli_analysis`, always in `-fba`: split every ELI-D basin population into its contributors, as a table with one column each for QTAIM atoms (Raub-Jansen: each ELI-D integration point goes to the QTAIM basin it lies in), Pipek-Mezey IBOs, Boys IBOs and NLMOs. For a single determinant an orbital's share is n_i ∫_Ω \|φ_i\|², so each column sums to the basin population. The orbital columns need a closed-shell wavefunction with occupations 0/2 (an open shell prints QTAIM only); the IBO columns need a `.gbw`, spherical `.molden` or `-dusk` and MINAO for every element, the NLMO column a spherical basis on every atom. A skipped column says why. All columns number atoms from 0, as the QTAIM and ELI-D tables do; repeated LP/BD labels carry (1), (2), ... |
| `-eli_family [wfn] [points]` | 0-2 | | ELI-D alpha/beta/triplet and ELI-q of `<wfn>` or `-wfn` as point values; with `-wfn` the points file must not carry a wavefunction extension. Console output. One-shot. ELIA and ELI-q_s,2 need the 2-RDM: an ORCA CAS/CI `.gbw` with its `PrintWF det` output as `<stem>.out` beside it; see [Correlated wavefunctions](Correlated-Wavefunctions.md#6-what-is-exact-what-is-approximate-what-is-refused). |
| `-fba [wfn]` | 0-1 | | Full bonding analysis of `<wfn>`, `-wfn` or the SCF of `-dusk` in one run: RGBI, IBOs (`<stem>.ibo_log`; skipped with the reason for an open shell or an element MINAO lacks), COBI (`<stem>.cobi_log`, reads the `-cobi_*` options), Laplacian along every bond, the QTAIM and ELI-D basins of `-eli_analysis`, and native NBO with NPA, E2 and NRT, plus the `-eli_contributions` table. On natural-orbital input the DI is the Mueller one and E2 becomes E2(D) against the sibling `<base>.gbw`; the exact DI/λ needs an ORCA CAS/CI `PrintWF det` output as `<stem>.out` beside the `.gbw`. See [Correlated wavefunctions](Correlated-Wavefunctions.md). |
| `-qtaim_eli <rho.cube> <eli.cube> <atoms> [bg]` | 3-4 | `bg 0` | Mask an ELI-D cube to the QTAIM basins of the listed atoms. `<atoms>` is comma-separated, **0-based**. One-shot. |
| `-qtaim_eli <wfn> <atoms> [res] [radius] [bg]` | 2-5 | | The same, computing both fields from a wavefunction. One-shot. |
| `-basin_grid <n>` | 1 | `1` | Basin-integration grid level. |
| `-basin_cube` | 0 | off | Integrate basins on a cube instead of walking the analytic gradient. |
| `-qct` | 0 | off | Interactive QCT (quantum chemical topology) menu. Also `-QCT`. |

Basins walk the analytic gradient by default; `-basin_cube` restores the older
cube-based path. ELI-D and the fitted densities still use a cube on purpose.
Both paths stop at the electron-density isosurface of 0.0001 e/bohr³; density
outside it is reported separately from the finite basin populations and volumes.

### Electrostatic potential and field gradient

The list of critical points ends with the electrostatics of the density matrix (exact integrals, no grid, no fit), in atomic units. It
needs the contracted basis (no `.wfn`/`.wfx`):

* V and |E| at every nucleus, without its own charge, and at every bond critical point. At an optimised geometry the field at the nuclei is the
  Hellmann-Feynman force per charge, so a value far above 0.1 on a light atom points to a wrong geometry or a poor basis.
* V<sub>zz</sub>, the largest principal value of the field gradient at a nucleus, and η = (V<sub>xx</sub> - V<sub>yy</sub>) / V<sub>zz</sub>.
  C<sub>Q</sub> = e Q V<sub>zz</sub> / h is the quadrupole coupling NMR and NQR measure, with the moments of Stone (2016) up to Kr; for iron the
  quadrupole splitting of the Mössbauer line is given instead. `-` for an atom with an ECP, whose core is missing.

At PBE0/def2-TZVP C<sub>Q</sub> comes out 4-9 % larger than measured in the gas phase (<sup>14</sup>N in N<sub>2</sub> -5.83 against -5.39 MHz, <sup>35</sup>Cl in
HCl -70.9 against -67.6, <sup>17</sup>O in water 10.8 against 10.2); Hartree-Fock is 20-25 % too large for <sup>14</sup>N in N<sub>2</sub> and HCN. The gradient sits in the core region: compare compounds at one method, and for metals use
a basis with a flexible core and check the functional: the splitting of ferrocene (2.4 mm/s) is 2.44 with PBE and 3.20 with PBE0.

### Aromaticity of rings

Every analysis that gives the delocalization indices also lists the rings and their aromaticity (`<stem>.qtaim_log`).
A ring is a shortest cycle of bond paths with δ(A,B) >= 0.25, of at most 10 atoms. In a sandwich the cycles M-C-C are shorter than the ring of the
ligand, so the search runs a second time without the metal atoms and its new rings follow at the end. Si, Ge, P, As and the other
non-metals from Si on are left out as well where they bind four or more connected atoms (CpSi<sup>+</sup>, CpGe<sup>+</sup>):

* PDI (Poater et al., Chem. Eur. J. 9 (2003) 400): the mean δ of the three para pairs of a six-membered ring; 0.105 in
  benzene, 0.010 in cyclohexane.
* FLU (Matito et al., J. Chem. Phys. 122 (2005) 014109): mean square deviation of δ from an aromatic bond, 0 in benzene,
  0.10 in cyclobutadiene. Rings of C-C, C-N and B-N bonds only; the references are 1.394 (benzene), 1.307 (pyridine) and 0.494
  (borazine), from QTAIM basins at PBE0/def2-TZVP, so FLU of another method is not exactly 0 in benzene.
* HOMA (Krygowski, J. Chem. Inf. Comput. Sci. 33 (1993) 70): from the bond lengths, 1 in benzene, 0 for its Kekulé structure,
  negative in cyclobutadiene. Bonds CC, CN, CO, CP, CS, NN, NO and BN.
* ICOBI(n): the [COBI](#crystal-orbital-bond-index-cobi) over all atoms of the ring (up to 9), 0.050 in benzene, 0.0002 in
  cyclohexane. It needs the contracted basis (no `.wfn`/`.wfx`) and falls with the size of the ring, so compare rings of one size.

The indices measure different things and can disagree: HOMA calls borazine aromatic (0.96, equal bonds), PDI and ICOBI(6) do
not (0.016 and 0.017). Bound to a metal a ring loses aromaticity by the electron count more than by its shape: ICOBI(5) is 0.104 in free C<sub>5</sub>H<sub>5</sub><sup>-</sup>,
0.094 in MgCp<sub>2</sub> and 0.042 in ferrocene; PDI is 0.030 in Cr(C<sub>6</sub>H<sub>6</sub>)<sub>2</sub>, its HOMA still 0.87.

## 7. Bonding analysis

Localised-orbital bonding descriptors. Two independent routes:

* **In house**: `-nbo` runs the NBO search, the hybrid analysis, second-
  order perturbative (E2) donor-acceptor energies and natural resonance theory
  (NRT) inside NoSpherA2, with no external program. NRT is solved as a convex QP
  over the simplex and parallelised over candidate structures. Each NRT bond
  order comes with its range over the weights whose D(w) lies within 0.1 % of the
  fit's: the fit determines a bond order only that far (benzene C-C 1.44-1.57).
  Orbital phases follow one rule, so the signed F(i,j) in the E2 table and the JSON do not depend on the
  LAPACK build: each NBO's largest NAO coefficient is positive (ties to the lowest index).
* **External**: `-nbo_external` writes a `.47` archive, calls `gennbo`, and parses the
  result. `-nbo_parse` parses an existing output.

`-rgbi` is a separate scheme (resonance-group bond indices) and `-npa` gives
natural population analysis on its own. `-ibo` gives IAO partial charges and
intrinsic bond orbitals (Knizia, JCTC 9 (2013) 4834) against the MINAO
reference basis, closed shell only. MINAO covers H to Rn: all electrons up to Kr, above that the valence over the
def2 (cc-pVnZ-PP) effective core, La to Lu with 4f, 5d and 6s. A lanthanide whose core potential holds the 4f shell is refused
(`-cobi` takes NAOs then). Cores are localised apart from the valence orbitals, and
orbitals that lie wholly on one atom, among which the functional has no preference, are those
that diagonalise the Fock matrix. The log says whether the localisation reached a maximum (no gradient and no direction that leads
up, from the second derivative). The IBOs are the highest maximum of eleven starts, always the same ones. Where several maxima
have the same value, as in aromatic rings, one of the equivalent sets is listed and the log says how many starts ended on another.

IAO charges of d<sup>0</sup> metals and lanthanides come out 0.5 to 0.7 e too low: the nearly empty d shell of the metal shares its
overlap with the ligands evenly and takes half an electron from them. `-ibo` and `-cobi` therefore print a second charge, `weighted`. It uses the same IAOs,
but a d or f shell counts by its occupation when they are orthogonalised, as in the NPA (s and p shells count fully).

* Groups 3 and 4 and lanthanides: take `weighted`. For F, Cl, O, H and CH<sub>3</sub> compounds of Sc, Y, La,
  Ce, Eu, Gd, Yb, Lu, Ti, Zr and Hf it deviates by 0.14 e from the NPA and 0.19 e from QTAIM on average, the IAO charge by 0.50 and 0.71 e.
* Without d or f shells in the minimal basis both are the same. For late transition metals the IAO charge is the published definition.
* In groups 5 to 7 and in d<sup>0</sup> oxides such as OsO<sub>4</sub>, `weighted` is closer to QTAIM and further from the NPA; on average the two differ by more than 1 e there, in OsO<sub>4</sub> by 0.8 e.
* For chlorides and for Ti, Zr and Hf even NPA and QTAIM differ by 0.5 e (Ti in TiCl<sub>4</sub> +0.78 and +2.05, `weighted` +1.69).

Bond indices, IBOs and bond lists use the IAOs as published; the weighting changes none of them.

All of these need a contracted basis, so `.gbw`, `.fchk` or `.molden` — not
`.wfn`/`.wfx`. On natural-orbital (correlated) input E2 is refused and replaced by the density
transfer and E2(D), and the DI uses the Mueller pair density; see
[Correlated wavefunctions](Correlated-Wavefunctions.md).

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-nbo [wfn]` | 0-1 | | NBO search, hybrids, E2 and NRT in house, on `<wfn>` or `-wfn`. |
| `-nbo_external [wfn]` | 0-1 | | For `<wfn>` or `-wfn`: write a `.47`, run external `gennbo`, parse the output. |
| `-nbo_parse <file>` | 1 | | Parse an existing `gennbo` output. |
| `-convert_to_47 [wfn]` | 0-1 | | Write the `.47` archive of `<wfn>` or `-wfn` and stop. |
| `-nbo_keywords <"...">` | 1 | | Extra `$NBO` keylist entries. |
| `-nbo_exe <path>` | 1 | | The `gennbo` executable. On Windows, `wsl:<path>` names a binary inside WSL. |
| `-nbo_dir <dir>` | 1 | | Working directory for the external run. |
| `-nbo_json <file>` | 1 | | Write the analysis as JSON. |
| `-nbo_47 <file>` | 1 | | Name for the written `.47`. |
| `-nbo_e2min <kcal>` | 1 | | Drop E2 interactions below this threshold. |
| `-nbo_threads <n>` | 1 | | Threads for the native NBO/NRT search. |
| `-nbo_keep47` | 0 | off | Do not delete the `.47` afterwards. |
| `-nbo_ref <scf>` | 1 | `<base>.gbw` beside the input | Natural-orbital (correlated) input: the SCF wavefunction whose Fock prices the donor → acceptor transfers, E2(D) = q (F_jj − F_kk). E2 itself stays refused. |
| `-nrt` | 0 | off | Run NRT (native) / request it in the keylist (external). |
| `-nrt_e2 <n>` | 1 | | NRT E2 threshold. |
| `-nrt_arrows` | 0 | off | Report NRT arrow (charge-transfer) contributions. |
| `-nrt_bond_scale <f>` | 1 | | Scale factor on the NRT bond orders. |
| `-nrt_max <n>` | 1 | | Maximum number of resonance structures kept. |
| `-nrt_atoms <list>` | 1 | | Restrict the resonance search to these atoms. |
| `-nrt_exhaustive` | 0 | off | Enumerate candidates exhaustively. |
| `-nrt_no_symmetry` | 0 | off | Skip symmetry detection. |
| `-nrt_no_components` | 0 | off | Do not split into components. |
| `-nrt_no_ion` | 0 | off | Exclude ionic structures. |
| `-nrt_rotate` | 0 | off | Native: a structure that is a symmetry image of one whose orbital sweeps converged starts its own sweeps from that structure's orbitals, rotated into place in the NAO basis, instead of the greedy fill. Sweeps on single runs: SF6 59124 -> 31900, TiCl4 9355 -> 2921, benzene 6157 -> 3424; bond orders over the 41 v2 molecules move by up to 2.2e-4. |
| `-nrt_target <D(w)>` | 1 | one search | Native only, implies `-nrt`: walk arrows again from every structure the fit weights and refit, until D(w) reaches the value, no new structure takes weight or the `-nrt_max` pool is full; `0` = until one of the latter. |
| `-nrt_screen <r\|off>` | 1 | off | Native, with `-nrt_target`: a walk that yields 200 or more new structures builds in full only those whose reduced cost, from orbitals taken from the walk root's untouched slots plus three sweeps, is below `r` - 16 at a time with their symmetry images, refitting in between. At `r` = 0.2 grown benzene, thiophene and PF5 run 2.4-2.9 times faster, but a structure whose orbitals settle late is missed: SF6 builds none of its walk and ends with D(w) 0.23 % above the unscreened fit, while thiophene, pyridine and Ni(CO)4 end below it through a different walk. |
| `-nrt_no_mirror` | 0 | mirror on | Native: switches off what is otherwise default since 2026-10-14 (formerly opt-in `-nrt_mirror`, still accepted): a single move that adds no formal-charge separation (sum over atoms of \|valence electrons - Lewis electron count\|), such as the allyl cation's bond shift, counts as a whole resonance arrow instead of a dropped intermediate; symmetry images complete the candidate set even where the walk passed them as intermediates; the walk from a symmetry reference of the parent explores the structures the parent's walk already reached. With it allyl's and the allyl cation's mirror bonds are equal (without: 0.744/0.721 in the minority spin, 1.463/1.445 in the cation; NBO 7 weighs the two mirror structures equally), a cation distorted by 0.006 A stays within the symmetric fit's 0.1 % range, and grown Ni(CO)4 keeps Td. Mean \|dBO\| against NBO 7 over the 41 v2 molecules: 0.0356 with, 0.0384 without (LiF 0.997 against 0.000, NaCl 0.000 against 1.000, CF3 beta 0.031 against 0.167); r2SCAN 0.0451 against 0.0477. Grown thiophene finds 50 % more structures with it. |
| `-nrt_stall <n>` | 1 | `0` = off | Native: a structure's orbital sweeps stop once Anderson mixing has not lowered the largest vector change by 0.1 % for `n` sweeps, instead of running to the cap of 200; the log counts the structures stopped this way. With `n` = 20, CPU time of single runs: Ni(CO)4 -41 %, SF6 -23 %, PF5 -20 %; 29 of the 41 v2 molecules give identical output, ten move by at most 1.6e-6 in D(w), BF4- by 5.5e-5, and Ni(CO)4 ends 0.05 % higher with bond orders moved by up to 0.0017; agreement with NBO 7 (mean \|dBO\| 0.0384 -> 0.0383) unchanged. Grown Ni(CO)4 (`-nrt_target 0`) ends 0.12 % higher with bond orders moved by up to 0.006. |
| `-nrt_parent <file.json>` | 1 | search's own | Native only, closed shell, implies `-nrt`: the NBO search places this Lewis structure (NBO's `$CHOOSE`) and NRT starts from it. JSON `{"format": "NoSpherA2 Lewis structure", "version": 1, "atoms": N, "lone_pairs": {"O1": 2}, "bonds": [["O1", "H2", 1]]}`: atoms as element + 1-based index or a bare index, valence lone pairs only, bond orders 1-3; a `.native.nbo.json` is read through its `"parent_lewis"`. Refused with a one-line reason on an unknown label, wrong element, duplicate bond, order outside 1-3, an electron count that does not add up, `three_centre` or `alpha`/`beta` entries, or a bond beyond `-nrt_bond_scale`. The log compares its rho(NL) with the search's own best structure. |
| `-npa [wfn]` | 0-1 | off | Natural population analysis with the per-orbital table. |
| `-npa_summary [wfn]` | 0-1 | off | NPA, totals only. |
| `-ibo [wfn]` | 0-1 | off | IAO charges and IBOs (Pipek-Mezey-like, exponent 4), listed as core / lone pair / bond-like / delocalised with IAO and Mulliken populations per atom. Closed-shell `.gbw`, spherical `.molden` or `.fchk`, or `-dusk`; refuses unrestricted. `-ibo_cube` writes them as cubes. |
| `-cobi [wfn]` | 0-1 | off | COBI: ICOBI and ICOHP of every pair with ICOBI >= 0.05, split by angular momentum, and every \|ICOBI(3)\| >= 0.01. `<stem>.cobi_mo` lists the share of every MO, `<stem>.cobi_curve` COBI(E) and ICOBI(E) from 40 eV below the HOMO to 10 eV above the LUMO. `.gbw`, spherical `.molden` or `.fchk`, or `-dusk`, closed or open shell; natural orbitals give the integrated indices without ICOHP and files. Part of `-fba`. |
| `-cobi_basis iao\|nao\|loewdin` | 1 | `iao` | Its orthonormal local basis. Where MINAO lacks an element, and for natural orbitals, `iao` becomes `nao` and the table says so. Implies `-cobi` except in `-fba`. |
| `-cobi_atoms <"C1,H2,C3"> [...]` | 1+ | | Also ICOBI(n) over each list of 2 to 9 atoms (1-based; the element may be left out and is not checked). Implies `-cobi` except in `-fba`. |
| `-cobi_sigma <eV>` | 1 | `0.3` | Gaussian width of COBI(E). Implies `-cobi` except in `-fba`. |
| `-pio [wfn] <A> [B]` | 1-3 | off | [Principal interacting orbitals](#principal-interacting-orbitals-pio) between fragments A and B (default: all other atoms), written to `<stem>.pio_log`. A fragment is a list of 1-based atoms and ranges without blanks, `Fe1,C2-C6`; the element may be left out and is not checked. In `-fba` when it is given. |
| `-pio_cube <n>` | 1 | `0` | Cubes of the first n pairs, `<stem>_PIO_<k>_A.cube` and `_B.cube` (`_alpha_`/`_beta_` for an open shell), on the grid of `-resolution` and `-radius`. Needs `-pio` and all orbitals of the SCF (no natural orbitals). |
| `-igmh [wfn] <A> [B]` | 1-3 | off | [Independent gradient model](#independent-gradient-model-igmh) between two fragments, given as for `-pio`: `<stem>.igmh_log` and the cubes `<stem>_IGMH_inter.cube`, `<stem>_IGMH_signed_rho.cube` on the grid of `-resolution` and `-radius`. In `-fba` when it is given. |
| `-rgbi [wfn]` | 0-1 | off | Resonance-group bond indices of `<wfn>` or `-wfn`. |
| `-rgbi_groups <"i,j,k"> [...]` | 1+ | | Explicit atom groups (comma-separated, per group). |
| `-rgbi_basis nao\|ano` | 1 | `ano` | Orbital basis used for RGBI. |
| `-rgbi_no_sym` | 0 | off | Disable symmetry use in RGBI. |
| `-rgbi_theta` | 0 | off | Report the RGBI mixing angles. |
| `-rgbi_EVs` | 0 | off | Report the RGBI eigenvalues. |

**Every `-nbo_*` and `-nrt*` sub-option must appear *after* the
`-nbo`/`-nbo_external`/`-nbo_parse`/`-convert_to_47` flag it belongs to** — they
are read by a loop starting at that flag's position, so anything earlier on the
line is ignored without a warning.

### Crystal orbital bond index (COBI)

`-cobi` gives the COBI of Müller, Ertural, Hempelmann and Dronskowski (J. Phys. Chem. C 125 (2021) 7959),
which LOBSTER computes for solids, for a molecule:

* COBI<sub>μν</sub>(E) = P<sub>μν</sub> Σ<sub>j</sub> c<sub>μj</sub> c<sub>νj</sub> δ(E - ε<sub>j</sub>) and, over z centres,
  COBI<sup>(z)</sup>(E) = 2<sup>1-z</sup> Σ<sub>p</sub> P<sub>μν</sub> ... Σ<sub>j</sub> c<sub>χj</sub> c<sub>μj</sub> δ(E - ε<sub>j</sub>), p running over all z! orders of the centres.
  ICOBI is its integral up to the HOMO; for two centres it is the Wiberg-Mayer bond order. An open shell adds its
  spins with prefactor 1 instead of 2<sup>1-z</sup>, the same number for a closed shell.
* ICOBI(3) is typically positive for electron-deficient (B-H-B +0.41, allyl cation +0.38) and negative for
  electron-rich three-centre bonds (XeF<sub>2</sub> -0.28, I<sub>3</sub><sup>-</sup> -0.39; PBE0/def2-TZVP).
* ICOHP = Σ P<sub>μν</sub> H<sub>μν</sub> in eV, μ on the first atom and ν on the second: every pair once, both spins added, negative
  when bonding. This is what LOBSTER lists in `ICOHPLIST.lobster` (plots usually show -COHP). Twice the sum over all pairs and the on-site
  terms add up to the sum of the occupied orbital energies. LOBSTER lists a spin-polarised run per spin; for an open shell the table has
  the sum and both spins.
* Molecular orbital energies have no common zero with a crystal's, and the local basis differs from LOBSTER's: compare
  trends, not digits.

The indices depend on the orthonormal basis. The default, IAOs, is a minimal basis that holds the occupied orbitals
exactly, as close as a molecule comes to LOBSTER's projection on a minimal basis. `loewdin` orthogonalises the whole
AO basis, whose diffuse functions reach over the neighbours: O<sub>2</sub> in def2-SVP has 2.39 instead of 2.00, and the
three-centre index of HF<sub>2</sub><sup>-</sup> drops from -0.175 to -0.015.

### Principal interacting orbitals (PIO)

`-pio` gives the PIOs of Zhang, Sheong and Lin (Chem. Eur. J. 24 (2018) 9639): the singular value decomposition of the block of
the density matrix between two fragments, in natural atomic orbitals. It pairs one orbital of A with one of B, and a few pairs
carry the whole bond:

```sh
NoSpherA2 -pio epoxide.gbw O1
```

* `index`: the share of the pair in the Wiberg bond index between the fragments, the squared singular value. All shares add up to
  the sum of the ICOBIs of `-cobi -cobi_basis nao` over the atom pairs across the cut. 1 is a full two-electron bond.
* `n(A)`, `n(B)`: the electrons in the two orbitals. 1/1 is a covalent bond, near 0/2 a donation from B to A; both add up to 2 for
  one electron pair. The index is close to n(A) n(B).
* Pairs with an index below 0.005 are left out. Degenerate pairs (the two π donations of an axial ligand) may be rotated among
  each other, and their compositions with them.

### Independent gradient model (IGMH)

`-igmh` shows where two fragments touch, after Lu and Chen (J. Comput. Chem. 43 (2022) 539). Every atom gets its Hirshfeld part of the
gradient of the density, w ∇ρ - ρ ∇w; δg is how much these gradients cancel between the fragments.

```sh
NoSpherA2 -igmh epoxide.gbw O1
```

* `<stem>_IGMH_inter.cube` is drawn as an isosurface (0.005 for weak contacts, 0.05 and more for bonds) and coloured by
  `<stem>_IGMH_signed_rho.cube`, sign(λ2)ρ: negative is attraction (hydrogen bonds near -0.03), about 0 van der Waals contact, positive repulsion.
* δG of a pair is the integral of its δg, `%` its share of all pairs across the cut, IBSIW = 100 δG / d² (d in Å) sets short
  and long contacts on one scale. The pairs add up to more than the integral between the fragments, as gradients within a fragment cancel too.
* The free atoms are Thakkar's, hydrogen the free atom (exponent 2), not the contracted one of the other Hirshfeld weights in NoSpherA2.
  δG of a pair depends on them by 1-3 %.

### Probability density analysis (PDA)

The most likely arrangements of **all** electrons at once: the local maxima of |Ψ(r₁ … r_N)|², each with the
probability that a snapshot of the electrons belongs to it (Lüchow and co-workers; Heuer, Reuter & Lüchow, *Molecules*
26 (2021) 911). How it works and what it can and cannot say: [Correlated wavefunctions](Correlated-Wavefunctions.md#10-probability-density-analysis--pda).
Console table and `<stem>.pda.json`. One-shot.

| Option | Args | Default | Description |
| --- | --- | --- | --- |
| `-pda [wfn]` | 0-1 | | Analyse `<wfn>` or `-wfn`: HF or DFT orbitals (one determinant), or the natural orbitals of a CI with its determinants beside them: `<stem>.ci_dets` of `-dusk` with `casci`/`fci`, or ORCA's `PrintWF det` output as `<stem>.out`. At most 200 electrons. |
| `-pda_samples <n>` | 1 | `10000` | Snapshots of \|Ψ\|². The error of a weight falls with the square root. |
| `-pda_dsim <bohr>` | 1 | `0.2` | Maxima whose electrons can be matched with no pair further apart than this count as one arrangement. |

### EQC energy decomposition

Rahm and Hoffmann's E = nX̄ + (Vnn − Eee) split of a bond-forming reaction,
fragments → parent, printed as X-analysis `-m 2` prints it (Q, covalency and
ionicity). Two modes:

* **Mode 1** (`-eqc <gbw> -eqc_frag ...`): the ORCA `.gbw` seeds DUSK, which
  re-converges the parent and then each fragment from the parent's density
  block, so every term comes from one program. `E(ORCA)` is read from the `.out`
  next to the gbw. With `-dusk <toml> -eqc -eqc_frag ...` the SCF of the toml takes its place, with its method, basis and ECPs.
  The log ends with the [ETS-NOCV](EQC-Energy-Decomposition.md#ets-nocv) decomposition of the same bond.
* **Mode 2** (`-eqc_wfn <parent> <frag> <frag> ...`): every term read from the
  files, no SCF. `.wfx` and `.fchk` carry their own energy; `.wfn`, `.gbw` and
  `.molden` need the ORCA `.out` of the same name beside them.

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-eqc [gbw]` | 0-1 | | Mode 1 on this ORCA gbw or `.fchk` with a pure basis (or `-wfn`), or on the SCF of `-dusk <toml>`. |
| `-eqc_frag <atoms> <charge> <mult>` | 3+ | | One fragment per triple, atoms 0-based as `0,2-4`; every atom in exactly one fragment. |
| `-eqc_method hf\|<functional>` | 1 | `hf` | DUSK method for Mode 1, a functional by its libxc name or a DUSK alias (`pbe`, `b3lyp`, `pbe0`, `tpss`, `r2scan`, ...); must be the gbw's. Double hybrids are refused (EQC has no MP2 term). |
| `-eqc_basis <name>` | 1 | from the gbw | Load the basis, and its ECPs, as `<name>.gbs` from DUSK's basis directory (`DUSK_BASIS_DIR`, else `dusk/data/basis` of the build tree; needed with ECPs); checked against the gbw. |
| `-eqc_nocv_cube <n>` | 1 | `0` | Mode 1: the deformation densities v (φ<sub>+</sub>² - φ<sub>-</sub>²) of the first n NOCV pairs as `<stem>_NOCV_<k>.cube` (`_NOCV_alpha_<k>`/`_beta_` for open-shell fragments), on the grid of `-resolution` and `-radius`. |
| `-eqc_cold` | 0 | off | Also converge every SCF from DUSK's own guess and report its iteration count. |
| `-eqc_wfn <files>` | 3+ | | Mode 2: parent first, then the fragments. |

Example, ethane into two methyl radicals:
`NoSpherA2 -eqc ethane.gbw -eqc_frag 0,2-4 0 2 1,5-7 0 2`.
Theory, every output line and the caveats: [EQC energy decomposition](EQC-Energy-Decomposition.md).

## 8. RI density fitting, SALTED and interaction energies

Two ways to get a density that is cheap to evaluate: fit the real one in an
auxiliary basis (`-ri_fit`), or predict the fitting coefficients with a trained
SALTED model (`-SALTED`). Both give the same object — a set of auxiliary-basis
coefficients — and both can then be partitioned, put on a grid, or used for
electrostatic interaction energies. Multipole restraints keep the fit's moments
honest.

A fitted or predicted density has **no orbitals**, so ELF, MO and RDG are not
available from it.

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-ri_fit <basis> [basis ...]` | 1+ | | RI-fit the density in these auxiliary basis sets, and use RI partitioning. Also `-RI_FIT`. Needs a wavefunction with its basis set (`.gbw`, `.fchk`, `.molden`; a `.wfx` or `.wfn` stops), and stops when the fit holds the wavefunction's electrons to worse than 0.1 % (1 % with `-multipole_moments`). |
| `-ri_fit auto_aux [elements...] [basis...]` | 1+ | | Generate the auxiliary set automatically (AutoAux of Stoychev, Auer and Neese 2017, as ORCA, pyscf and DUSK: l up to max(2 l_val, l_orb + l_inc), l_val counted outside an ECP core); element symbols right after `auto_aux` restrict which elements it is generated for, the basis names that follow fill the rest (first match wins). |
| `-multipole_moments <scheme> [lmax]` | 1-2 | off; omitted `lmax` is `0` | Restrain atomic moments up to `lmax` (0-8). The fit restrains atom-centred auxiliary coefficients for charges and dipoles; orders 2 and above use grid-partitioned rows for stability. It does not constrain the total electron count exactly. `Hirshfeld`, `TFVC`, `MBIS` and `EMBIS` supply the targets. `Nuclear`, `Mulliken` and `Sanderson` use atom-centred charge-only order 0; any supplied order is ignored. |
| `-multipole_strength <w>` | 1 | `1.0` | Weight of the multipole restraints. Must be positive. |
| `-write_ri_coefs` | 0 | | Fit and write `RI_COEFS.npy`. One-shot. |
| `-ri_cube <...>` | | | Cube of the fitted density. Also `-RI_CUBE`. |
| `-SALTED <model>` | 1 | | Predict the density with a SALTED model — a directory or a `.salted` file. Also `-salted`. |
| `-no_salted_charge_correction` | 0 | correction on | Keep the predicted coefficients as the model gives them. By default every SALTED prediction (not a `-coef` file) is shifted to hold exactly N = sum over the predicted atoms of (Z - core electrons of the model's ECP block) - `-charge` (or the `-mtc` part's charge) + the charge the spherical fill took on, so the total with the filled atoms is exact. In a table run with a CIF the count is that of the asymmetric unit (each atom weighted by 1 / its site multiplicity, filled atoms with their fill charge; with `-mtc` the part's own asymmetric unit, earlier parts' atoms included), because the displayed cluster around it is cut anywhere and has no known charge; every atom of the cluster moves by the same fraction of its population. Only the l = 0 coefficients move: atom A takes dN max(pop_A, 0) / sum_B max(pop_B, 0) along S_AA^-1 q_A (q: integrals of its l = 0 functions, S_AA: their overlap), the smallest change of its own l = 0 block in the overlap norm, so population ratios and atomic dipoles stay as predicted. The log prints the count before and after, with the part that the spherically filled atoms' charge moved, and warns when the model itself misses by more than 0.5 e (the fill's part not counted). A merged prediction is corrected once, after stitching. The molecules of `-interaction_energy` and `-interaction_energies` are corrected to the charge given after each structure (0 if none). The same correction as SALTED's `prediction.charge_correction: population`, except that an atom with a negative l = 0 population is left alone here, where SALTED shifts it the wrong way. The total charge is not read from an xyz comment line: give it with `-charge`. Must come before `-SALTED_COEFS`. |
| `-SALTED_COEFS` | 0 | | Predict and write the coefficients only. Needs `-wfn` (or `-xyz`) first. One-shot. Also `-salted_coefs`. |
| `-SALTED_distance <model> <xyz> [eigcut]` | 2-3 | | How far each atom of `<xyz>` lies outside the training span of `<model>` (a `.salted` file or a folder, models chosen per atom as `-SALTED` does): the lambda = 0 kernel novelty `nov0` = 1 - \|k0^zeta V\|^2 / (p0.p0)^zeta, 0 inside the span of the model's reference environments and towards 1 outside it, with V V^T the pseudo-inverse of (F0 F0^T)^zeta over eigenvalues above `eigcut` (default `1e-10`, SALTED's; not stored in the file). Also the largest kernel `kmax0` and the cosine to the closest reference environment. One row per atom (1-based) and model: `assigned` is the model `-SALTED` predicts the atom with; for an atom predicted as a first-shell mean of several models it is the first of them and the others are listed as `shared`; a subgroup's model for the same element is an `alternative`. An atom of an element no model has is `filled`, an atom of a model's element with nothing within the cutoff `empty environment` (both go to the spherical fill, `nov0` is printed as `-`). Prints the table and the per-element median and maximum, and writes `<xyz stem>_salted_distance.csv` in the working directory (the model path quoted, with forward slashes; adding the reference row of `kmax0` and p0.p0). For an integer zeta nov0 is also split exactly over the neighbour-pair channels of the lambda = 0 features (the unordered pair of neighbour elements a feature multiplies; the atom's own element is one of its neighbours, since the centre counts in its own density): channel c gets h_c(r, r) / (p0.p0)^zeta of the atom's residual r outside the span of the references, with h_c(x, y) = (x_c.y_c)(x.y)^(zeta-1). The shares are never negative and sum to nov0; at zeta = 1 they are the channel blocks of the linear residual. Under each `ok` row two lines say where the novelty lies, every number a percentage of nov0 unless marked otherwise. `from:` names the (at most two) channels the atom has whose fraction of nov0 most exceeds their share of the atom's own descriptor, its `environment` \|p0_c\|^2 / p0.p0: the excess, fraction - environment, sums to 0 over the channels, and a positive one marks a channel that carries more of the novelty than of the descriptor. Each comes with its fraction, its environment and the ratio of the two, and with `absent` when the references are zero on it (below). The channels are not ranked by their raw fraction because the atom itself counts in its own element's neighbour density: the self channel (C-C for a C) holds most of the descriptor (64-99 % on the phosphazene demo) and so a large fraction of nov0 even where the references cover it (P-P is 48 % of P1's nov0 there, against 88 % of its descriptor; the self channel has the largest fraction in 28 of the 45 atoms and a negative excess in all of them). Nor by the ratio, which a channel with almost no weight in the descriptor would top. The atom's remaining channels follow as `its other channels`. `missing neighbours` are channels on which the atom's features are exactly zero while their share is positive: the combination of reference environments closest to the atom has those neighbours and the atom does not. The two largest are named, the rest given as `others`; all percentages on the line add up to 100 up to rounding. `elements:` does the same for elements (channel (e, e) counts fully to e, (e, f) half to each, for the fraction and the environment alike), with the elements the atom has nothing of as `missing`. Numbers below 10 are printed with two significant digits, values under 0.01 as `<0.01`. On the phosphazene demo with comboV9_4, N8 reads `from: N-P 26 % of nov0 (5.5 % of the descriptor, 4.8x), Cl-Cl 5.7 % (0.77 %, 7.4x, absent), its other channels 56 %; missing neighbours: N-C 4 %, C-C 3.1 %, others 4.9 %`. A closing line names the channels an atom has on which every reference environment of its element is zero among the features the model kept (`Channels absent from the kept features of the model's references: Cl: H-N (atoms 4, 6), N-N (atoms 4, 5, 6, 7), ...` on the same demo); a reference with that element barely inside its cutoff counts as having the channel. A channel the model's FPS kept no feature of cannot be absent this way and is reported apart, from the geometry: an atom has channel (a, b) when a and b both lie within rcut of it (the atom itself counts for its own element; with both neighbour lists where they differ), and a further line, printed only when there are any, names those channels per element (`Channels the model keeps no features for: Cl: N-Cl (atoms 4, 5, 6, 7); H: N-Cl (atom 33); N: N-Cl (atoms 8, 9, 10); P: N-Cl (atoms 1, 2)`). They add nothing to the shares and do not change nov0. For a non-integer zeta there is no split (its shares are no sums of squares). Also writes `<xyz stem>_salted_distance.json`: every row of the CSV, the channel shares per pair (`share` of nov0, `fraction` of nov0, `environment` = \|p0_c\|^2 / p0.p0, `excess` = fraction - environment, `enrichment` = fraction / environment or null where the environment is 0, `absent`) and per element (`share`, `fraction`, `environment`, `excess`, `enrichment`), the absent channels, the atom's channels the model keeps no features for (`unrepresented`), and per model its zeta, every channel it keeps no features for (`unrepresented`) and per species whether K_MM took the Cholesky or the eigendecomposition path. An `eigcut` that is not a number stops. Needs the model's features: a model folded at zeta = 1 (`ENVW`) stops. `-no_gpu_salted` must come before it. One-shot. |
| `-SALTED_Training` | 0 | | Generate SALTED training data. Needs `-wfn` and `-ri_fit` first. One-shot. |
| `-interaction_energy <A> [<qA>] <B> [<qB>]` | 2-4 | charge 0 | Interaction energy between two fitted densities. With `-SALTED` both are predicted, otherwise both are RI-fitted. Electrostatics and repulsion from the densities; polarization -1/2 sum alpha F^2 at each nucleus in the field of the partner's nuclei and fitted density, with DUSK's CE polarisabilities (neutral atoms, the ion value only for a single-atom molecule; not scaled by a CE k_pol), and D4 dispersion of the pair minus the two molecules (EEQ charges, total charge the fitted density's rounded). An element without a CE polarisability stops. An integer after a structure is its net charge; a SALTED prediction is corrected to it (see `-no_salted_charge_correction`). An .xyz without one is neutral, a wavefunction keeps its own charge. One-shot. |
| `-interaction_energy <A> <A.npy> <B> <B.npy>` | 4 | | The same from pre-computed coefficient files. One-shot. |
| `-interaction_energies <job>` | 1 | | Every contacting molecule pair in the crystal, from a job file with one `molecule <structure> [<charge>] [<coef.npy>]` line per unique molecule; the charge works as for `-interaction_energy`. `E_pol` and `E_disp` as for `-interaction_energy`. Writes the table `interaction_energies.txt` (job key `output <file>`) and, for energy frameworks, the same rows at full precision as `<output stem>.json` (`<output stem>.pairs.json` if `output` itself ends in `.json`): `molecules`, `model` (`repulsion_overlap`, `repulsion_exchange`, `d4`, and `scale`, the factor of each term in `E_tot`, all 1: this model sums its terms unscaled), `pairs` (per contact pair `A`, `B`, `symop`, `n`, `distance`, `weight` (neighbours of A with this energy), `centroid_A`, `centroid_B` (Cartesian), `E_ele`, `E_pol`, `E_disp`, `E_rep`, `E_xc`, `E_tot`; `E_rep` + `E_xc` is the exchange-repulsion), `cell_dipole_energy`, and with the job key `lattice <R>` the lattice energy per molecule as `lattice` (`radius`, `pairs`, the six terms, `E_tot_dipole_corrected`). kJ/mol and angstrom. |
| `-repulsion_overlap <f>` | 1 | `0.0` | Overlap-repulsion weight in the interaction energy. Must be >= 0. |
| `-repulsion_exchange dirac\|pbe\|b88\|r2scan` | 1 | `dirac` | Exchange functional for the repulsion term. |
| `-d4 <functional>` | 1 | `pbe` | Functional whose D4 damping parameters the dispersion takes (`pbe`, `pbe0`, `b3lyp`, `tpss`, `r2scan`, `wb97x`, `hf`, `blyp`, ... as DUSK's `d4_parameters`, case insensitive). An unknown name stops when the energy is computed. Must come before `-interaction_energy`. |
| `-classify_atoms <...>` | | | Geometry-based atom-type classification. |
| `-classify_atoms_list <...>` | | | The same over a list of structures. |
| `-calc_featomic_descriptor <...>` | | | featomic descriptor for one structure. |
| `-calc_featomic_descriptors <list>` | 1 | | One descriptor `.npy` per structure named in the list file. |
| `-geometry_aid_cutoff <r>` | 1 | `3.5` | Neighbour cut-off for the geometry-aid model. |
| `-geometry_aid_center_weight <w>` | 1 | `1.0` | Weight of the central atom in the descriptor. |
| `-geometry_aid_metals` | 0 | off | Include metals in the classification. |

## 9. X-ray constrained wavefunction fitting

Fit the wavefunction against the measured structure factors: a lambda scan in
which the X-ray agreement statistic is traded against the energy. Every SCF
iteration integrates the density on the atom grids and transforms it into
F_calc. The SCF is DUSK's; it stores the two-electron integrals when they fit its memory budget.

Everything about the crystal comes from `-cif`: cell, symmetry, positions,
U_iso, U_ij, the Gram-Charlier C and D, the wavelength and the anomalous
dispersion (`_atom_type_scat_dispersion_real/imag`, or per site
`_atom_site_dispersion_*`). For every lambda the run writes
`NA2_<lambda>.tscb`, `.wfn` and `.fchk` (and `_Fcalc.txt` with `-print_F`), where
`<lambda>` loses its decimal point and is padded to seven digits (0.01 gives
`NA2_0010000`).
The SCF details go to `SCF.log`.

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-do_XCW` | 0 | off | Run the XCW lambda scan. Needs `-cif`, `-hkl` and `-XCW_settings`. |
| `-XCW_settings <file>` | 1 | | Settings file; see [settings-file keywords](#settings-file-keywords). |
| `-xcw_partition grid\|ri` | 1 | `grid` | How XCW shares the density among the atoms for F_calc. `grid`: the grid weights (`-hirsh` default). `ri`: an RI fit of the density in the `-ri_fit` basis (AutoAux without one), (mu nu\|P) from BITE held in memory over mu <= nu only (half the square; `-tune NOSPHERA2_XCW_RI_FULL` keeps the square, `NOSPHERA2_XCW_RI_PACK_CHECK` compares the two), or contracted on every evaluation by BITE's J-engine when it would not fit what `-mem` leaves (`NOSPHERA2_XCW_RI_DIRECT` forces that); with `-tshb` each step's `.tshb` is that same fit (`NOSPHERA2_XCW_TSHB_FIT` fits the density anew, `NOSPHERA2_XCW_TSHB_TABLE` writes the `.tscb` beside it); with `-multipole_moments` its atomic moments are restrained to the grid partition of that scheme (`hirshfeld`, `tfvc`, `mbis`, `embis`, exact derivative at fixed shares), to Mulliken charges (linear in D, exact) or to fixed Nuclear / Sanderson charges. `-tfvc`, `-mbis` and `-embis` work on the `grid` route too: their shares are refit to XCW's own density (stand-alone `make_chi` / MBIS / EMBIS fits on the XCW grid, MBIS and EMBIS to 1e-6) inside an SCF solve while the density moves by more than 1e-3 (MBIS/EMBIS loose there, 1e-2 of that move), held once it moves less, and between solves of a step until the refit moves F by less than 1e-5 of max \|F\|. |
| `-xcw_casci <orbitals> <electrons>` | 2 | off | Fit the CI weights of that active space instead of the orbitals (closed-shell RHF only). The RHF at lambda 0 is converged once and its orbitals stay fixed; the CI is DUSK's (`dusk::CIOperator`), and the active space sits above the doubly occupied ones and the internal ones stay doubly occupied. Each lambda of the settings file minimises E + lambda x Criterion over the CI vector (Newton on the unit sphere, from the last step's vector), prints the table row and a line with the four largest determinant weights \|c\|^2 and the active natural occupations, and writes `NA2_<lambda>.*` from the natural orbitals. Not with `-tfvc`, `-mbis`, `-embis` or `gaussian_halt`. Example: `-xcw_casci 2 2`. |
| `-xcw_excited <root>` | 1 | off | Fit the population p of one excited state (closed-shell RHF only). The RHF at lambda 0 is converged once on DUSK's own J/K builder (the CIS products need non-symmetric exchange, so the device J/K is not used), its CIS (TDA, `dusk::tddft`) root `<root>` (0 the lowest singlet) gives the unrelaxed excited density D_exc, and p in [0, 1] of D(p) = (1 - p) D_0 + p D_exc is fitted to the data by regula falsi on d Criterion / dp; orbitals, both densities and the atoms' shares stay fixed. Prints the root's excitation energy and oscillator strength, then p, E(p) = E_0 + p omega and the fit, and writes `NA2_0000000.*` from the natural orbitals of D(p). The lambdas of the settings file are not used. Not with `-xcw_casci`, `-tfvc`, `-mbis`, `-embis` or `gaussian_halt`. Example: `-xcw_excited 0`. |
| `-xyz <file>` | 1 | | The grown molecule, for a settings file with `grown`, in the Cartesian frame of the CIF's cell with the asymmetric unit where the CIF has it. An atom no symmetry operation makes from a CIF atom, or a copy moved by whole cell edges only, stops the run. |
| `-twin <9 numbers>` | 9 | | Twin laws applied to the reflections, as in [section 2](#2-scattering-factors-and-tsctscb-tables). |
| `-mem <MB>` | 1 | | When given, caps the (mu nu\|P) that `-xcw_partition ri` holds (beyond it the tensor is contracted directly); without it that is sized from the memory the job can have. Half of it is DUSK's budget for the stored two-electron integrals; beyond it they are recomputed in every build, or streamed from `save_eri`'s file. `SCF.log` starts with a [table of what each way costs](#memory-for-the-two-electron-integrals). |
| `-acc <0..4>` | 1 | `2` | XCW's integration grid and that of each `.tscb`. |
| `-xcw_int_precision <eps>` | 1 | `1e-10` | Integral screening threshold of the Fock build (DUSK's own default is `1e-12`). |
| `-scf_backend dusk` | 1 | `dusk` | The SCF of the fit; `dusk` is the only one accepted (occ's is removed), as is the settings keyword `scf_backend`. |
| `-xcw_extrapolate` / `-no_xcw_extrapolate` | 0 | on | Seed each lambda step from the density extrapolated through the two previous steps (RHF only). |
| `-xcw_incremental` / `-no_xcw_incremental` | 0 | off | Build the two-electron Fock part from the change of the density each iteration. |
| `-rgbi` | 0 | off | Roby-Gould bond indices of each refined wavefunction, written to `NA2_<lambda>_RGBI.txt`. |
| `-print_F` | 0 | off | Write the F_calc table of every converged lambda step, `NA2_<lambda>_Fcalc.txt`. |
| `-convert_XCW <stdout> <step>` | 2 | | Import lambda steps from a Tonto XCW log. One-shot. |

The lambda table prints the Criterion, GooF^2 against F or F^2 (whichever is
refined against; its 1/\|H\|^2-weighted form under `weighted`), GooF(F^2) always,
R1, the energy, the perturbation lambda x Criterion and the target quantity,
energy + perturbation, which each lambda step minimises.

The grid's block products run on the GPU by default; `-gpu_itensor` and
`-cpu_itensor_fp32` in [section 10](#10-performance-and-hardware) choose how. The
partitioning flags of [section 3](#3-partitioning-grids-and-basis) and
`-all_charges` apply to each `.tscb` written. Developer knobs, through
`-tune NAME=value` (all of them in [Tuning knobs](Tuning-Knobs.md#xcw-x-ray-constrained-wavefunctions)): `NOSPHERA2_XCW_GRID_DIRECT` (direct-sum transform instead of
Fourier-Bessel), `NOSPHERA2_NO_INVERSION_SCREENING` (integrate both h and -h)
and `NOSPHERA2_DEBUG_ASYMFACT` (print the symmetry factors). For density-following shares: `NOSPHERA2_XCW_WEIGHT_UPDATE=k` (refit at every k-th evaluation inside the SCF instead of between solves; `0` freezes them per step, the reference), `NOSPHERA2_XCW_WEIGHT_FTOL` (default `1e-5`), `NOSPHERA2_XCW_WEIGHT_TOL` (MBIS/EMBIS fit, default `1e-6`), `NOSPHERA2_XCW_WEIGHT_DTOL` (density move that refits inside a solve, default `1e-3`, `0` between solves only), `NOSPHERA2_XCW_WEIGHT_MIX` (SQUAREM on the MBIS/EMBIS fits, default `1`, `0` the plain fixed point), `NOSPHERA2_XCW_TFVC_OLD` (the stand-alone Becke+TFVC weight pass instead of the TFVC-only one), `NOSPHERA2_XCW_CHI_FALLBACK` (make_chi's chi = 1 for a bond whose line density has no minimum, instead of d_A/d_B at the line's inflection), `NOSPHERA2_XCW_WEIGHT_CHECK` (how far the shares move F and R1 over a step) and `NOSPHERA2_XCW_ADJOINT_CHECK` (now after the first step).

Example, run in `tests/P1_test`:
`NoSpherA2 -do_XCW -no_gpu -cif P1_test.cif -hkl P1_subset.hkl -XCW_settings test_settings_save.txt -no_date`,
with `test_settings_save.txt` holding
`normal normal_conv params 177 basis_set sto-3g max_iter 100 F charge 0 mult 1 rhf start 0 step_size 0.01 end 0.05 save_eri p1_eri.bin`.

### Settings-file keywords

The file is one stream of whitespace-separated keywords, on one line or many,
and case does not matter. A keyword that takes a value is followed by it. An
unknown keyword stops the run, and so does a file without `basis_set`.

**Model and scan**

| Keyword | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `basis_set <name>` | 1 | required | Orbital basis from the built-in library, e.g. `sto-3g`, `def2-svp`. XCW applies no ECP: a def2 set on an element beyond Kr (a valence set for an ECP core) is refused unless `basis_overrides` is given; use an all-electron set such as `jorge-DZP`, or `sto-3g` up to Xe. |
| `basis_overrides <file>` | 1 | | Per-element replacement bases from a BSE JSON file, relative to the settings file; other elements keep `basis_set`. |
| `params <n>` | 1 | `1` | Number of refined parameters, subtracted from the reflection count in the GooF and criterion denominators. Without it the run warns and uses 1. |
| `charge <n>` | 1 | `0` | Total charge of the model. |
| `mult <n>` | 1 | `1` | Spin multiplicity. |
| `rhf` \| `uhf` \| `rohf` | 0 | `rhf` | Restricted, unrestricted or restricted open-shell Hartree-Fock; the last one given counts. `rohf` is highly experimental and not validated yet: do not use it for production work. It keeps one set of orbitals for both spins (core doubly, open singly occupied), so `<S^2>` is exactly S(S+1) and the core is never spin-polarised. It runs on the unrestricted Fock builds with Roothaan's effective Fock matrix ((F_a + F_b) / 2, the core-open block from the minority spin's Fock matrix, the open-virtual block from the majority's, its open and virtual blocks raised until core < open < virtual) for DIIS (CDIIS only) and the Roothaan step, and on one shared rotation for SOSCF, TRAH and `stability_check`. Which open-shell state it reaches depends on the guess: P1 sto-3g cation, NoSpherA2's guess -1961.654403 Eh, the same state ORCA 6.1 reaches from `HCore`; ORCA's `PAtom`, `Hueckel` and `PModel` guesses give -1961.740685, -1961.752406 and -1961.753352. Written as unrestricted `.fchk`/`.wfn` with equal alpha and beta orbitals. |
| `grown` | 0 | off | The model is a grown molecule rather than the asymmetric unit; needs `-xyz`. Symmetry operations it applies explicitly leave the sum and the atom weights are solved to count every position once. |
| `cluster_symmetry` \| `nocluster_symmetry` | 0 | on | For a `grown` cluster that whole space-group operations map onto itself (`SCF.log` lists them): the density behind F_calc, the criterion, the orbitals and the scattering-factor table keep those operations. F_calc leaves them out of its sum, which is right only for such a density; with `nocluster_symmetry` equivalent atoms can drift apart at lambda > 0 and lower the criterion by it. In a `uhf` singlet an operation may swap alpha and beta, which the starting guess decides; the multiplicity is not touched. A run with a partly filled degenerate level is repeated with free orbitals, the criterion still averaged. An operation that maps only single ions or fragments onto themselves, each by another lattice translation, does not count: F_calc keeps it in the sum. A cluster that no operation maps onto itself is not affected. |
| `wavelength <lambda>` | 1 | from the CIF | Wavelength in Angstrom; overrides `_diffrn_radiation_wavelength`. |
| `start <x>` | 1 | `0` | First lambda. |
| `end <x>` | 1 | `1` | Last lambda, inclusive. |
| `step_size <x>` | 1 | `0.01` | Lambda increment. |

**Fit target**

| Keyword | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `f` \| `f2` | 0 | `f` | Fit against F or F^2. |
| `weighted` | 0 | off | Fit the 1/\|H\|^2-weighted residual self-energy criterion instead of the classical goodness of fit. |
| `i_sigma <x>` | 1 | `2` | Only reflections with I/sigma(I) >= x enter the fit and the scale, i.e. F/sigma(F) >= 2x. R1(all) and Crit(all) still use all. |
| `free_set <percent> [seed]` | 1-2 | off; seed `0` | Keep about that share of the reflections (above 0, at most 50 percent) out of the scale, extinction, weights, fit and A^2, and add the columns `Crit(free)` and `R1(free)` to the lambda table. Symmetry equivalents and Friedel mates always go together; the choice depends only on h k l and the seed, so it stays the same when the hkl file is cut or extended. `Crit(free)` is the mean squared residual over sigma of the free reflections above `i_sigma`, against F or F^2 and with `weighted` as the fit, but always with the sigmas of the hkl file and without subtracting parameters, so it is not directly comparable with `Criterion`. The run ends with the lambda of the lowest `Crit(free)`; the scan is not stopped there, and small differences can be noise: repeat with another seed. The atoms and ADPs come from the CIF, whose refinement normally used all reflections, so the set is free of the wavefunction fit only and `R1(free)` is not a true free R. R1(all), wR2(all) and Crit(all) still include the free set. Not with `-twin`, `-xcw_casci` or `-xcw_excited`. Example: `free_set 10`. |
| `extinction <model> [iso\|aniso] [fixed] [start]` | 1-9 | | Extinction correction; `<model>` is `shelx` (`zachariasen`), `bc_gaussian` or `bc_lorentzian`. Isotropic, refined and starting at `1e-4` unless told otherwise. With `aniso` the start may be the six tensor values `X11 X22 X33 X12 X13 X23`; one value starts the tensor isotropic. Needs a wavelength. |

**SCF convergence**

One convergence preset and one damping preset; the individual keywords after
them override single values.

| Preset | Target change | DIIS error | Orbital gradient | Max density change | RMS density change |
| --- | --- | --- | --- | --- | --- |
| `sloppy` | `3e-5` | `1e-4` | `5e-4` | `1e-4` | `1e-5` |
| `normal` (default) | `1e-6` | `1e-5` | `7e-5` | `1e-5` | `1e-6` |
| `tight` | `5e-7` | `5e-6` | `3e-5` | `1e-6` | `1e-7` |
| `very_tight` | `1e-7` | `1e-6` | `1e-5` | `1e-7` | `1e-8` |

| Preset | Damping | Level shift | Switched off below DIIS error |
| --- | --- | --- | --- |
| `slow_conv` | `0.8` | `1.0` | `1e-5` (both) |
| `normal_conv` (default) | `0.5` | `0.5` | `1e-3` (damping), `1e-2` (shift) |
| `fast_conv` | none | none | |

| Keyword | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `conv <x>` | 1 | preset | Change of the target quantity, energy + lambda x Criterion. |
| `conv_diis <x>` | 1 | preset | DIIS error. |
| `gradient <x>` | 1 | preset | Orbital gradient. |
| `maxp_diff <x>` | 1 | preset | Largest change of the density matrix. |
| `rmsp_diff <x>` | 1 | preset | RMS change of the density matrix. |
| `max_iter <n>` | 1 | `100` | SCF iterations per lambda step. |
| `damp <alpha>` | 1 | preset | Density damping factor. |
| `shift <x>` | 1 | preset | Level shift. |
| `diis_damping <x>` | 1 | preset | DIIS error below which damping is switched off. |
| `diis_shift <x>` | 1 | preset | DIIS error below which the level shift is switched off. |
| `DIIS_size <n>` | 1 | `8` | Fock matrices CDIIS and ADIIS extrapolate over. |
| `nodiis` | 0 | off | Roothaan steps (with damping and level shift) where DIIS would extrapolate; the DIIS error is still measured for the convergence check. |
| `nososcf` | 0 | off | No SOSCF: a cold start goes from DIIS to TRAH at the DIIS error SOSCF would start at (`3.3e-3`). |
| `notrah` | 0 | off | No TRAH: warm starts and steps that are lost or stuck take SOSCF instead; with `nososcf` as well, DIIS (or Roothaan) finishes every step. |
| `stability_check` | 0 | off | At every converged step, the lowest eigenvalue of the orbital Hessian (energy plus the model term, extinction included) by Davidson on at most 40 Hessian products, each one Fock build, reported in `SCF.log` as a minimum or a saddle point. A saddle point is followed along its eigenvector (rotations of 0.1, 0.2, 0.4, 0.8, the other sign if the first rises) and the step goes on from the lowest point found, at most twice per step. TRAH needs it too: a closed shell in `uhf` starts from the same spin-averaged guess as `rhf`, alpha = beta, which no SCF method breaks, so without it and with `broken_symmetry 0` the run ends on the RHF solution even where that is a saddle point of the UHF energy (P1 sto-3g: eigenvalue -0.128, 18.2 mEh above the broken-symmetry minimum). It covers real instabilities within the ansatz only: RHF-to-RHF under `rhf` (run `uhf` to see RHF-to-UHF ones), UHF-to-UHF under `uhf`, never complex ones. |
| `broken_symmetry [angle]` | 0-1 | `5` for `uhf` with mult 1, else off; `45` without an angle | Closed-shell `uhf` only (mult 1): the alpha HOMO and LUMO of the guess are rotated by the angle in degrees (0 is off, at most 90), the beta orbitals left alone, as ORCA's `GuessMix`, so the run can reach a broken-symmetry solution. On P1 sto-3g it reaches the minimum `stability_check` finds from the RHF saddle point in 28 Fock builds instead of 75-83. Applies to a cold start only; later lambda steps start from the previous one. With `rhf` or an open shell the output says `A broken-symmetry guess was requested but applies to closed-shell UHF only; the guess is left as it is.` |
| `soscf` | 0 | | Accepted and ignored; SOSCF is on unless `nososcf`. The ladder is Roothaan < DIIS < SOSCF < TRAH: a cold start runs DIIS until the DIIS error is below `3.3e-3`, then SOSCF (quasi-Newton steps on the orbital rotations, L-BFGS); TRAH takes over when SOSCF stalls or raises the target twice, and runs warm starts (the previous lambda step or a `.fchk` restart) from their first iteration. SOSCF and TRAH start from the natural orbitals of the best density of the step, semicanonical in the Fock matrix. |
| `check_hessian` | 0 | off | Finite-difference check of the Hessian-vector product on the first second-order step, reported in `SCF.log`; enters TRAH once the DIIS error is below `1e-2`. |
| `df_basis <name>` | 1 | | Density-fit the Fock build with this auxiliary basis, e.g. `def2-universal-jkfit`. |
| `hessian_df_basis <name>` | 1 | automatic | Density-fit only the second-order (SOSCF/TRAH) Hessian products with this auxiliary basis from the built-in library, e.g. `def2-universal-jkfit`; the Fock build and the converged result stay exact. `none`: exact Hessian products. Unset: exact while the two-electron integrals fit the memory; beyond it `def2-universal-jkfit` if its tensor fits, else exact products screened 100 times more loosely than the Fock build. A named basis is dropped, with exact products, when its tensor does not fit. Redundant with `df_basis`. |
| `scf_backend dusk` | 1 | `dusk` | Accepted for old settings files; `occ` stops the run. |
| `guess_basis <name>` | 1 | | Start the first lambda from a Hartree-Fock converged in this smaller basis, projected into the orbital basis. |
| `load_wfn` | 0 | off | Start the first lambda from `NA2_<start>.fchk` of an earlier run. |

**Stored integrals and grid precision**

The stored two-electron integrals depend on the structure and the basis only, so
saved ones serve every later scan of the same model.

| Keyword | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `i_double` | 0 | off | The grid's AO values and block products in double precision instead of single. |
| `save_eri <path>` | 1 | | Write the stored two-electron integrals for a later run, as `<path>.dusk` (DUSK's format). |
| `read_eri <path>` | 1 | | Reuse `<path>.dusk`; a file of another basis or geometry is refused and the integrals are built and written there. Over DUSK's budget the file is streamed instead of loaded. Unused with `df_basis`. |

**Analysis and output**

| Keyword | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `gaussian_halt` | 0 | off | Test the residuals of the strong reflections for normality at each lambda, add the A^2 column and recommend a halting lambda. |
| `strong_cutoff <x>` | 1 | `3.0` | \|F\|/sigma above which a reflection counts as strong for `gaussian_halt`. |
| `nbo` | 0 | off | Also write `NA2_<lambda>.47`, an NBO input, for every lambda. |

## 10. Performance and hardware

GPU acceleration is **on by default** for the Fourier transform, the XCW grid
products, the SALTED equicomb step, the Becke/TFVC grid weights and the fitted
density, with a silent CPU fallback when no device or runtime is found. Single
precision is used where it is safe; the double-precision alternative is one flag
away in each case. See
[GPU and CPU do not agree bitwise](Troubleshooting.md#gpu-and-cpu-do-not-agree-bitwise)
for the sizes of the differences.

| Flag | Arguments | Default | Meaning |
| --- | --- | --- | --- |
| `-cpus <n>` | 1 | all | OpenMP threads. **Does not reach the native NBO/NRT search** — that reads `-nbo_threads` only, and without it takes every core regardless of `-cpus`. |
| `-mem <MB>` | 1 | `1000.0` | Memory budget (drives the tsc block size and the slices of a SALTED prediction). |
| `-no_gpu` | 0 | | Disable every GPU path. |
| `-gpu_fp64` | 0 | off | Double precision on the GPU throughout. |
| `-gpu_fp32` | 0 | off | Force single precision. |
| `-gpu_grid` / `-no_gpu_grid` | 0 | on | Grid weights on the GPU. |
| `-gpu_density` / `-no_gpu_density` | 0 | on | Fitted-density evaluation on the GPU. |
| `-gpu_salted` / `-no_gpu_salted` | 0 | on | SALTED equicomb on the GPU. |
| `-gpu_itensor` / `-no_gpu_itensor` | 0 | on | XCW grid products on the GPU (the Fock build is DUSK's, on the CPU). |
| `-gpu_cublas` / `-no_gpu_cublas` | 0 | on | Use cuBLAS when the runtime is present. |
| `-gpu_blas` | 0 | off | Route the dense linear algebra through the GPU BLAS. |
| `-cpu_itensor_fp32` / `-no_cpu_itensor_fp32` | 0 | off | Single precision for XCW's grid products on the CPU, as the device path runs; it makes the XCW energy jitter by about 1e-8 Eh between iterations. |
| `-gflops` | 0 | off | Report achieved GFLOP/s. |
| `-basin_grid <n>` | 1 | `1` | Basin-integration grid level (also a cost knob). |

## 11. Diagnostics, testing and developer flags

These exist for development and regression testing. They are listed for
completeness; their arguments and behaviour are not part of any stable
interface and can change without notice.

| Flag | Meaning |
| --- | --- |
| `-test` | Run the built-in test suite. |
| `-profiling [root]` | Profiling run; `root` defaults to `tests`. Also `-profile`. |
| `-tune NAME[=VALUE]` | Set a developer knob for this run; a bare `NAME` means `1`. Every knob is listed in [Tuning knobs](Tuning-Knobs.md); `-tune list` prints them with their defaults and stops. |
| `-partitioning_test` | Partitioning regression test. |
| `-test_RI` | RI-fitting regression test. |
| `-RI_WFN_DIFF` | Compare a fitted density against the wavefunction it came from. |
| `-NNLS_TEST` | Non-negative-least-squares self-test. |
| `-lahvatest`, `-lukas_test` | Ad-hoc development tests. |
| `-rkpts`, `-skpts` | Read / save the k-point set. |
| `-out <file>` | Rename the log file (read before the parser, so position-independent). |
| `-h [word]` | The help, or only its sections whose title contains `word` (`-h gpu`, `-h bonding`); also `--h`, `-help`, `--help`. Printed to the console. |
| `-mask <file.fab>` | Solvent-mask contribution read when the XCW settings file has the `mask` keyword. |
| `-beta_spheres` | The default; undoes `-no_beta_spheres`. |
