# Tuning knobs

Every developer knob NoSpherA2 reads, with its default and what it changes.
They are set on the command line:

```powershell
.\NoSpherA2.exe ... -tune NAME=VALUE -tune OTHER_NAME
```

* `-tune` is repeatable; a bare `NAME` means `NAME=1`.
* `-tune list` prints every knob below with its default and stops. A name
  that is not below is still set, and the console (stderr) says it is no
  knob this build documents.
* Knobs are applied before any other option is parsed, live only in the
  process, and are restored when the run ends, so one in-process run (the DLL,
  the test binary) never leaks a knob into the next. They used to be environment
  variables; setting them in the environment no longer does anything.
* An on/off knob is on whenever it is set, whatever its value, unless the
  table says `0` turns it off. The NAO switches are off for `0`.
* Numeric knobs that fall outside their range are ignored (with a message) and
  the default stays, except the RGBI thresholds, which stop the run.

None of this is a stable interface. Most knobs exist to compare a fast path
against its reference, to time one stage, or to make a rare branch testable.
A knob that changes results says so in the table; a run that sets one is not a
default run.

The source column names the file that reads the knob (in one of the folders of `Src/core/`, where file names are unique).
`python scripts/check_tuning_knobs.py` lists any knob in the sources that this
page does not mention, and any name here that no source reads any more. The
first two columns are also the table `-tune list` prints (`documented_knobs` in
`Src/core/base/tuning.cpp`), and the script checks that the two agree.

## XCW (X-ray constrained wavefunctions)

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOSPHERA2_XCW_RCHECK=<fchk>` | unset | Scale, extinction and R1 of that converged wavefunction against this model and data, its F_calc in `rcheck_Fcalc.txt`, then stop: no integrals, no SCF. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_ERI_NO_BUDGET` | off | Store the two-electron integrals whatever `-mem` leaves. | `XCW_wrapper.cpp` |
| `NOSPHERA2_ERI_DYNAMIC` | off | The stored-integral Fock build hands rows out dynamically, longest first. J and K then vary at round-off (1e-15 relative) between runs; the default fixed cyclic order is bit for bit reproducible at a given thread count. No gain measured. | `stored_eri.cpp` |
| `NOSPHERA2_XCW_ADJOINT_CHECK` | off | Check the grid transform against its adjoint at a random symmetric D, after the first converged step. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_TSHB_FIT` | off | With `-xcw_partition ri -tshb`: fit the density anew for the `.tshb` instead of reusing the partition's own fit. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_TSHB_TABLE` | off | Write the `.tscb` table beside the `.tshb`, to compare the two. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_TSCB_BY_F` | off | Match the grid route's table columns to the scatterers by the closest f instead of by atom id or label. | `structure_factors.cpp` |
| `NOSPHERA2_DEBUG_ASYMFACT` | off | Print the deleted symmetry operations, the surviving ones and every atom's symmetry factor. | `structure_factors.cpp` |
| `NOSPHERA2_NO_INVERSION_SCREENING` | off | Integrate both h and -h instead of taking -h as the conjugate. | `structure_factors.cpp` |
| `NOSPHERA2_SOSCF_START` | `3.3e-3` | DIIS error below which a cold start hands its orbitals to SOSCF (or TRAH under `nososcf`). | `SCF_solver.cpp` |
| `NOSPHERA2_TRAH_FIRST_TRUST` | unset | Trust radius of the first TRAH step of a run, instead of the one the last run reached. | `SCF_solver.cpp` |
| `NOSPHERA2_TRAH_FIRST_TOL` | `1` | Factor on the micro-iteration tolerance of the first TRAH step of a run. | `SCF_solver.cpp` |

### XCW grid partition

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOSPHERA2_XCW_GRID_DIRECT` | off | Direct-sum transform of the grid instead of Fourier-Bessel. | `xcw_grid.cpp` |
| `NOSPHERA2_XCW_GRID_FB_H` | `0.25` | Node step h r_max of the 4-point Lagrange table of the Fourier-Bessel transform; error ~ (h r)^4. | `xcw_grid.cpp` |
| `NOSPHERA2_XCW_GRID_DTOL` | `0` (off) | Work in progress, no significant speed-up yet. Incremental F_calc in SCF iterations outside TRAH: a grid block keeps its rho from the last iteration while its bound on \|df_g\| (electrons), summed over the iterations it is kept, fits in its atom's share of this value; an atom with no block integrated keeps its transform. Host, Fourier-Bessel and grid partition only. | `xcw_grid.cpp` |
| `NOSPHERA2_XCW_GRID_PTOL` | `0` (off) | Work in progress, no significant speed-up yet. Incremental perturbation in SCF iterations outside TRAH: a grid block keeps its part of P from the last iteration while its bound on the entries of lambda P (Eh) fits in this value. Host only. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_GRID_FULL` | `8` | Work in progress. Every how many incremental evaluations F_calc and the perturbation are built from every block again. | `xcw_grid.cpp` |
| `NOSPHERA2_XCW_GRID_TIME` | off | Wall time of each grid stage, printed per call. | `xcw_grid.cpp` |
| `NOSPHERA2_XCW_GRID_AO_TOL` | `-acc` cutoff | AO value below which a block drops an AO; below 1e-20 also turns the Morton reordering off. | `structure_factors.cpp` |
| `NOSPHERA2_XCW_GRID_NO_MORTON` | off | Keep the grid points in shell order instead of Morton order. Sums do not depend on the order; only the speed does. | `structure_factors.cpp` |
| `NOSPHERA2_XCW_GRID_CHUNK` | `512` | Points per AO block; `0` uses the three radial bands. | `structure_factors.cpp` |
| `NOSPHERA2_XCW_GRID_SLAB` | 4 chunks | Points per radial slab inside which the Morton order sorts the directions, so that a block is a patch of a thin shell; `0` sorts the positions over the whole atom grid. | `structure_factors.cpp` |
| `NOSPHERA2_XCW_GRID_TSCB_OLD` | off | Build every step's `.tscb` on the tsc route instead of the grid's own per-atom transform. | `structure_factors.cpp` |
| `NOSPHERA2_XCW_GRID_FCHECK` | off | F_calc from the written table against the one the SCF used at the same density. | `XCW_wrapper.cpp` |

### Density-following shares (`-tfvc`, `-mbis`, `-embis` under XCW)

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOSPHERA2_XCW_WEIGHT_UPDATE=k` | `-1` | Refit the shares at every k-th evaluation inside the SCF instead of between solves; `0` freezes them per step (the reference). | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_WEIGHT_DTOL` | `1e-3` | Density move that refits the shares inside a solve; `0` refits between solves only. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_WEIGHT_FTOL` | `1e-5` | A step is solved again while the refit moves F by more than this fraction of max \|F\|. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_WEIGHT_TOL` | `1e-6` | Convergence of the MBIS/EMBIS fits (never tighter than the grid's own). | `xcw_weights.cpp` |
| `NOSPHERA2_XCW_WEIGHT_MIX` | `1` | SQUAREM on the MBIS/EMBIS fits; `0` the plain fixed point. | `xcw_weights.cpp` |
| `NOSPHERA2_XCW_WEIGHT_CHECK` | off | How far the shares move F and R1 over a step. | `XCW_wrapper.cpp` |
| `NOSPHERA2_XCW_TFVC_OLD` | off | The stand-alone Becke + TFVC weight pass (the reference) instead of the TFVC-only one. | `xcw_weights.cpp` |
| `NOSPHERA2_XCW_CHI_FALLBACK` | off | `make_chi`'s chi = 1 for a bond whose line density has no minimum, instead of d_A/d_B at the line's inflection. Changes the shares. | `xcw_weights.cpp` |

### XCW RI partition (`-xcw_partition ri`)

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOSPHERA2_XCW_RI_FULL` | off | Keep (mu nu\|P) as the full square instead of mu <= nu (twice the memory). | `xcw_ri.cpp` |
| `NOSPHERA2_XCW_RI_PACK_CHECK` | off | Compare 2 B^T D of the square and of the packed store at a random symmetric D. | `xcw_ri.cpp` |

## RI fitting and integrals

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOS_RI_SCREEN` | `3e-7` | Screening threshold of the three-centre integrals; `0` evaluates every shell triple. | `libCintMain.cpp` |
| `NOS_RI_FAR` | `1e-14` | erfc overlap below which an auxiliary shell is treated as a point multipole (far field); `0` turns the far field off. | `libCintMain.cpp` |
| `NOSPHERA2_RI_ROWS_NOCUT` | off | Evaluate every shell for the RI rows (the reference the equivalence test compares against). | `integrator.cpp` |
| `NOSPHERA2_RI_PENALTY_LOOP` | off | Add the penalty rows one by one (`add_penalty_row`) instead of collected; both give the same H to the last bit. | `integrator.cpp` |

## Grids and scattering factors

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOS_SF_DIRECT` | off | Direct sum for every atom instead of Fourier-Bessel on the prototype shells. | `sf_kernels.cpp` |
| `NOS_SF_FB_L=<L>` | D/2 | Fourier-Bessel expansion order instead of half the prototype's largest Lebedev degree; forces every atom onto Fourier-Bessel. | `sf_kernels.cpp` |
| `NOS_SF_FB_EXACT` | off | Fourier-Bessel without the \|k\| interpolation table; forces every atom onto Fourier-Bessel. | `sf_kernels.cpp` |
| `NOS_SF_FB_FORCE` | off | Fourier-Bessel for every atom, also where the direct sum would be faster. | `sf_kernels.cpp` |
| `NOS_GRID_OLD` | off | The tsc grids of accuracy 2 and 3 as before 29 Nov 2026. By default those take Treutler–Ahlrichs shells and steps the Lebedev orders by row: accuracy 2 `NOS_GRID_PRUNE_C=5`, `NOS_GRID_TA=0.01`, `NOS_GRID_TA_N=20` and 3 orders up from Na on; accuracy 3 the same with `NOS_GRID_TA_N=30`, `NOS_GRID_TA_H=3` and 1 order up for Na–Ar, 2 from K on; both with `NOS_GRID_FLOOR_N=14`. A knob set by hand replaces its part; `NOS_GRID_ANG` replaces the row steps. The XCW F_calc grid takes the same scheme; accuracy 1, 4 and 5 and the analysis grids are unchanged. | `GridManager.cpp`, `AtomGrid.cpp` |
| `NOS_GRID_OLD_FLOOR` | off | `lebedev_low` as the innermost angular floor for every element, not only from K on. | `AtomGrid.cpp` |
| `NOS_GRID_FLOOR_Z=<z>` | 18 | The floor of `NOS_GRID_FLOOR_N` (else `lebedev_low`) only for Z > z; the 6-point sphere below. | `AtomGrid.cpp` |
| `NOS_GRID_FLOOR_N=<n>` | lebedev_low, tsc acc 2/3: 14 | The Lebedev set closest to n points as the innermost angular floor from Z > `NOS_GRID_FLOOR_Z` on; `NOS_GRID_OLD_FLOOR` wins over it. | `AtomGrid.cpp` |
| `NOS_GRID_PRUNE_C=<c>` | 1, tsc acc 2/3: 5 | Experimental: the angular order ramps up linearly to c·R_Bragg/5 instead of R_Bragg/5 (20 reaches 4 R_Bragg); the ramp skips the negative-weight Lebedev sets 74, 230 and 266. | `AtomGrid.cpp` |
| `NOS_GRID_TA=<s>` | off, tsc acc 2/3: 0.01 | Experimental: Treutler–Ahlrichs M4 radial grid with s times the LMG shell count. | `AtomGrid.cpp` |
| `NOS_GRID_TA_N=<a>` | off, tsc acc 2: 20, acc 3: 30 | Experimental: with `NOS_GRID_TA`, at least a + 5·row(Z) radial shells whatever the basis (ORCA DefGrid form); `NOS_GRID_TA=0.01` makes it the whole count. | `AtomGrid.cpp` |
| `NOS_GRID_TA_R=<b>` | 5 | Experimental: the `NOS_GRID_TA_N` floor becomes a + b·row(Z). | `AtomGrid.cpp` |
| `NOS_GRID_TA_H=<d>` | 0, tsc acc 3: 3 | Experimental: adds d·(row(Z) − 3) shells to the `NOS_GRID_TA_N` floor from the fourth row on. | `AtomGrid.cpp` |
| `NOS_GRID_TA_XI=<f>` | 1 | Experimental: scales the Treutler–Ahlrichs ξ (tabulated H–Kr, 1 beyond). | `AtomGrid.cpp` |
| `NOS_GRID_TA_ZMIN=<z>` | 1 | Experimental: elements below Z = z keep the log radial grid when `NOS_GRID_TA` is set. | `AtomGrid.cpp` |
| `NOS_GRID_ANG=<k>` | 0 | Experimental: steps both Lebedev orders of every atom grid up k table entries. | `GridManager.cpp` |
| `NOS_GRID_ANG_Z=<z>` | 1 | Experimental: `NOS_GRID_ANG` acts only on elements from Z = z on. | `GridManager.cpp` |
| `NOS_GRID_ANG_LO=<j>` | 0 | Experimental: steps the Lebedev orders of elements below `NOS_GRID_ANG_Z` by j entries (negative = fewer points). | `GridManager.cpp` |
| `NOS_GRID_OUTER=<k>` | off | Experimental: radial shells beyond k·R_Bragg use the Lebedev order `NOS_GRID_OUTER_S` entries below the maximum (never 74, 230 or 266, never below the floor). | `AtomGrid.cpp` |
| `NOS_GRID_OUTER_S=<s>` | 2 | Experimental: Lebedev table steps `NOS_GRID_OUTER` drops. | `AtomGrid.cpp` |
| `NOS_GRID_ECP=<r>` | off | Experimental: at tsc accuracy 2/3 an ECP atom sizes its radial grid by the row of its Z − n_core electrons, at least row r (3); implies `NOS_GRID_ECP_CORE`. | `AtomGrid.cpp`, `GridManager.cpp` |
| `NOS_GRID_ECP_CORE` | off | Experimental: MBIS and EMBIS take the restored spherical ECP core off the molecular grid and integrate it on a 400-point radial grid of its own atom (EMBIS: times a 110-point Lebedev sphere). | `AtomGrid.cpp` |
| `NOS_RI_GRID_ACC=<n>` | 2 | Accuracy of the partition grid behind the RI multipole restraints, which ignores `-acc`. | `integrator.cpp` |
| `NOS_MBIS_BECKE` | off | MBIS/EMBIS moments summed over every grid with Becke weights instead of each atom's own grid with the atom weights. | `AtomGrid.cpp`, `GridManager.cpp` |
| `NOS_MBIS_CRIT=<c>` | 1e-5 | MBIS/EMBIS stop once the largest change of a pro-atom density in one iteration, the integral of its absolute change in electrons, falls below c, or once that change is below 1e-3 and the charge change still to come, the largest charge change of one iteration times the SQUAREM extrapolation factor, stays below c in two tested passes in a row. | `AtomGrid.cpp` |
| `NOS_MBIS_MIX=<m>` | 1 | SQUAREM extrapolation (Varadhan and Roland 2008) of the MBIS/EMBIS iteration over the log widths (EMBIS: matrix log of alpha) and the populations, the widths weighed by their population, a step kept only when it lowers the residual or does not lower the MBIS objective L by more than `NOS_MBIS_LTOL`; 0 is the plain fixed point. | `AtomGrid.cpp` |
| `NOS_MBIS_LTOL=<l>` | 1e-4 | An extrapolated MBIS/EMBIS step that raises the residual is still kept while it lowers L by no more than l; L on the atom grids is not exactly what the EM step raises and falls slightly along slow directions, where a stricter l rejects the long steps and the stop rules then end the fit short of the fixed point. Also the rise of L over the window of the charge drift stop (`NOS_MBIS_QTOL`) below which L counts as settled. | `AtomGrid.cpp` |
| `NOS_MBIS_MAXIT=<n>` | 500 | Iteration cap of MBIS/EMBIS. A fit that reaches it returns the state with the highest L and warns. | `AtomGrid.cpp` |
| `NOS_MBIS_LSTALL=<l>` | 1e-7 | MBIS/EMBIS also stop once the residual is below ten times the criterion and the objective L rose by less than l over the last 100 iterations; a flat maximum otherwise keeps the extrapolated distance up long after L stopped moving. | `AtomGrid.cpp` |
| `NOS_MBIS_START=<f>` | 1 | Scales the start widths of MBIS/EMBIS by f, to check the result does not depend on the start. | `AtomGrid.cpp` |
| `NOS_MBIS_OR` | off | The old test: stop once either the largest charge change or the largest width change falls below the criterion. | `AtomGrid.cpp` |
| `NOS_MBIS_NOQSTOP` | off | MBIS/EMBIS without the charge stop under `NOS_MBIS_CRIT`: only the pro-atom densities decide, at several times the iterations where a flat direction leaves the charges unchanged. | `AtomGrid.cpp` |
| `NOS_MBIS_RESEED=<n>` | 0 | Before MBIS stops with two shells of one atom at one width, merge them and split the widest shell up to n times (SMEM), keeping the result of higher L. | `AtomGrid.cpp` |
| `NOS_MBIS_MERGE=<t>` | 0.3 | MBIS merges two shells of one atom once the absolute log ratio of their widths falls below t, summing the populations and keeping <r>; their split is a flat direction the fit otherwise crawls along and ends wherever the start sends it. 0 never merges. | `AtomGrid.cpp` |
| `NOS_MBIS_QTOL=<q>` | min(5e-4, 50 crit) | MBIS/EMBIS stop once no atomic charge moved by more than q electrons and L rose by less than `NOS_MBIS_LTOL` over the last `NOS_MBIS_QWIN` iterations, in three iterations in a row, whatever the residual; along a flat valley L hardly changes while the charges creep on by less than the physical uncertainty of the partition, while on a ridge they stand still for tens of iterations as L still climbs before they turn. 0 leaves only the residual tests. | `AtomGrid.cpp` |
| `NOS_MBIS_QWIN=<n>` | 10 | Window in iterations of the charge drift stop under `NOS_MBIS_QTOL`. | `AtomGrid.cpp` |
| `NOS_MBIS_NEWTON=<0\|1>` | 1 | Finish MBIS and EMBIS with trust-region Newton steps on the exact Hessian of L in the populations and log widths (MBIS) or the populations and six shape-tensor components (EMBIS), once SQUAREM brings the residual below 1e-2 or after `NOS_MBIS_NGATE` iterations. The gain of a step is measured by the trapezoid rule on the gradient at both ends; a step is kept when that gain is at least a tenth of the predicted one (MBIS also asks that the grid sum of L does not fall by more than `NOS_MBIS_LTOL`, EMBIS that it stays within 10 `NOS_MBIS_LTOL` of the last kept point, since its grid sum is noisier near the maximum and can rise without bound as a diffuse shell collapses), a rejected step shrinks the radius, the radius doubles only after a good step that reached the boundary, and four rejects in a row fall back to SQUAREM. MBIS scales the step as a whole so no population falls below half; EMBIS cuts each shell on its own so its population stays above half and its tensor within a factor e^2 of its start, and a shell below 0.1 electrons that the step would empty is emptied. Stops when the step is unconstrained and moves no charge or width by more than the criterion. 0 runs SQUAREM to the end. | `AtomGrid.cpp` |
| `NOS_MBIS_NGATE=<n>` | 30 | Iteration after which the Newton finish starts even if the residual is still above 1e-2. | `AtomGrid.cpp` |
| `NOS_MBIS_NMAX=<n>` | 3000 | Largest number of active variables (two per shell for MBIS, seven for EMBIS) for which the Newton finish builds and diagonalises the Hessian; larger systems stay on SQUAREM. | `AtomGrid.cpp` |
| `NOS_MBIS_BFGS=<b>` | 3 | Between exact Hessians the Newton finish updates its model by BFGS along each accepted step, but only while the curvature the gradient change measures along the step is at most b times the model's; a larger one means the model is far off and the exact Hessian is rebuilt instead. 0 takes every update with positive curvature. | `AtomGrid.cpp` |
| `NOS_MBIS_KILLN=<n>` | 0.5 | A shell that a Newton step would drive below minus its own population is emptied if it holds less than n electrons; a step that only just empties it does so below 0.1 electrons, as before. | `AtomGrid.cpp` |
| `NOS_MBIS_TWIN=<t>` | 0.02 | MBIS merges two shells of an atom whose fit has not settled yet once the absolute log ratio of their widths falls below t; `NOS_MBIS_MERGE` applies once it has. Twins this close are one shell split along a flat direction. 0 waits for the atom to settle. | `AtomGrid.cpp` |
| `NOS_MBIS_SCREEN=<s>` | 1e-6 | MBIS/EMBIS evaluate a shell in a chunk of grid points only while its bound there, the shell's largest value at the chunk's nearest distance, reaches s times the own atom's smallest pro-density in the chunk; a dropped shell moves no share by more than s. 0 evaluates every shell everywhere. | `AtomGrid.cpp` |
| `NOS_MBIS_NOAUFBAU` | off | Start MBIS/EMBIS from the old shell table instead of the Aufbau start, where the shells in ascending width hold the electrons of n = 1, 2, ... in Madelung order with (n-1)d and (n-2)f inside. | `AtomGrid.cpp` |
| `NOS_MBIS_DVAL0=<s>` | 0 | With the Aufbau start, the d-block metals (groups 3-12, Lu and Lr included) start with all but s of the ns electrons in the (n-1) shell. The default s = 0 leaves the outermost shell empty, and an empty shell never refills, so these atoms fit one shell fewer; a small s lets EM regrow it, and s = 2 restores the full Aufbau start. | `AtomGrid.cpp` |
| `NOS_MBIS_ANISO=<r>` | 20 | EMBIS keeps every eigenvalue of a shell's exponent tensor within a factor r of the middle one. A needle- or disc-shaped shell can sit on the points of the angular grid and raise the objective without bound; converged shells stay far below the bound and are not touched. | `AtomGrid.cpp` |
| `NOS_EXP_CRT` | off | The CRT `exp` in MBIS/EMBIS instead of the four-wide `exp_kernel` (within 1 ulp). | `AtomGrid.cpp` |
| `NOSPHERA2_CHI_DEBUG` | off | Print a checksum of the TFVC chi matrix. | `AtomGrid.cpp` |
| `NOS_DENSITY_ACCURACY` | `5e-5` | Accuracy the primitive screening of the density holds, in (0, 1). Looser values move ELI-D basin populations. | `wfn_io.cpp` |
| `NOS_MACROMOL_CELLS` | off | Take the cell-listed fitted-density cube below the 10000-atom threshold too, to A/B it against the plain loop. | `properties_calculation.cpp` |
| `NOS_SALTED_CHUNK=<n>` | from `-mem` | Centres per slice of a SALTED prediction: featomic and the per-lambda features hold every centre of a slice at once, 1-3 MB per centre for the GARLIC models. Unset, a slice is what fits `-mem` (else 4 GiB, or half the free memory if less) by the model's shapes, at most 8192. Each slice sees the whole structure as environment. 0 predicts every centre in one slice. | `SALTED_predictor.cpp` |

## GPU

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOSPHERA2_GPU_BACKEND=cuda\|hip` | probed | Pick the GPU backend instead of probing for one. | `gpu_dispatch.cpp` |
| `NOSPHERA2_GPU_BATCH=<n>` | fits the card | Cap the atoms per structure-factor batch, to exercise batching on a card large enough not to need it. | `sf_gpu.cu` |
| `NOSPHERA2_GRID_LOCAL=1` | off | Force the local (near-centre) grid-weight kernel that only molecules wider than a few hundred centres reach. | `grid_gpu.cu` |
| `NOSPHERA2_BLAS_GPU_MIN_FLOP` | 4e9 x fp64 ratio / 64 | Flop count above which `-gpu_blas` sends a product to the device. `-gflops` re-derives it. | `blas_gpu.cu` |
| `NOS_BASIN_GPU_MIN_US` | `15` | The basin field goes to the device only if one host evaluation costs at least this many microseconds. | `basin_integration.cpp` |
| `NOS_BASIN_GPU_FIBERS` | `256` | Trajectories each device feed advances together. | `basin_integration.cpp` |
| `NOS_BASIN_GPU_PROFILE` | off | Time the device basin-field kernels. | `basin_field_gpu.cu` |

## Basin integration (QTAIM, ELI-D)

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOS_BASIN_SKIP` | `5e-5` | Electrons per molecule the lightest points may move instead of being climbed; `0` climbs every point. | `basin_integration.cpp` |
| `NOS_BASIN_STEP_CAP` | `2000` | Steps one trajectory may take before it is given up (at least 100). | `basin_integration.cpp` |
| `NOS_BASIN_STEP_RELAX` | `1.5` | Factor by which a shortened step grows back toward the base step, in [1, 4]. | `basin_integration.cpp` |
| `NOS_BASIN_SHRINK` | on | A floor step that fails to rise halves and tries again; `0` turns it off. | `basin_integration.cpp` |
| `NOS_BASIN_SHRINK_FLOOR` | `0.0625` | Fraction of the base step below which a failing step stops halving, in (0, 1]. 1/64 clears more stalls but splits near-degenerate lone pairs. | `basin_integration.cpp` |
| `NOS_ADP_CAP` | `8` | Adaptive step: at most this many times the validated floor step. | `basin_integration.cpp` |
| `NOS_ADP_GROW` | `0.99999` | Adaptive step: midpoint cosine that earns a doubling. | `basin_integration.cpp` |
| `NOS_ADP_KEEP` | `0.999` | Adaptive step: below this cosine the step is thrown away and retaken at the floor. | `basin_integration.cpp` |
| `NOS_ADP_REACH` | `0.25` | Adaptive step: fraction of the distance to the nearest maximum. | `basin_integration.cpp` |
| `NOS_BETA_MARGIN` | `0.9` | Beta spheres stay within this fraction of the smallest sampled safe radius, at most 1. | `basin_integration.cpp` |
| `NOS_BASIN_MEMO` | on | Streaming runs memoise visited voxels' basins; `0` turns it off. | `basin_integration.cpp` |
| `NOS_BASIN_MEMO_MB` | `256` | Memory of that memo in MB. | `basin_integration.cpp` |
| `NOS_BASIN_ROTATE` | on | Rotate the angular grids of the basin-integration grid; `0` turns it off. | `basin_integration.cpp` |
| `NOS_BASIN_SCAN_REVERSE` | off | Scan seed voxels in the opposite order (diagnostic; results must not change). | `b2c.cpp` |
| `NOS_ELI_SHELL_DIST` | `1.2` | Bohr within which near-degenerate ELI-D shell maxima merge into one basin, in [0, 10); `0` turns the merge off. | `eli_analysis.cpp` |
| `NOS_ELI_SHELL_TOL` | `0.05` | Relative value difference up to which those maxima count as degenerate, in [0, 1). | `eli_analysis.cpp` |
| `NOS_ELI_SHELL_SADDLE` | `0.99` | Two shell maxima join when the ELI-D between them never drops below this times the lower one, in [0, 1). | `basin_unify.cpp` |
| `NOS_ELI_SHELL_PERSIST` | `5e-4` | Shell persistence: two shell maxima of one atom join when the arc between them dips less than this; `0` turns it off. Measured safe window 5e-4 to 6e-4. | `basin_unify.cpp` |
| `NOS_ELI_SHELL_SADDLE_LOG` | off | Log each shell join and persistence decision. | `basin_unify.cpp` |

## Bonding analysis (RGBI, NAO, NBO)

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOS_RGBI_PINV_CUTOFF` | `1e-5` | Singular values below which RGBI pseudo-inverses cut, > 0. Out of range stops the run. | `rgbi.cpp` |
| `NOS_RGBI_PAIR_TOL` | `1e-4` | Window in which RGBI pairs ionic eigenvalues and spares lone pairs, in (0, 1). | `rgbi.cpp` |
| `NOS_RGBI_GROUP_LP` | `0.99` | RGBI groups drop ionic pairs as lone pairs above this, in (0, 2). | `rgbi.cpp` |
| `NOS_RGBI_PAIR_LP` | `0.999` | RGBI atom pairs drop ionic pairs as lone pairs above this, in (0, 2). | `rgbi.cpp` |
| `NOS_RGBI_NONREL_FREEATOM` | off | Non-relativistic free atoms instead of sf-X2C-1e for all-electron atoms (comparison only). | `rgbi.cpp` |
| `NOS_RGBI_FREE_ATOM_MAXITER=<n>` | occ's default | Cap the free-atom SCF iterations, so the unconverged warning is testable. | `rgbi.cpp` |
| `NOS_RGBI_NO_FREEATOM_CACHE` | off | Recompute every free atom, neither reading nor writing either cache. | `rgbi.cpp` |
| `NOS_FREEATOM_CACHE_DIR=<dir>` | `~/.cache/NoSpherA2/free_atom_cache` | Directory of the free-atom disk cache; empty or `off` disables the disk cache alone. | `rgbi.cpp` |
| `NOS_RGBI_PARALLEL_FREEATOM` | off | Compute the free-atom SCFs concurrently up front; the serial loop then finds them cached. Opt-in because occ's SCF is not shown re-entrant. | `rgbi.cpp` |
| `NOS_RGBI_NO_PIN` | off | Do not pin occ to one thread for the free atoms (measures the pin's cost; open shells may then vary). | `rgbi.cpp` |
| `NOS_RGBI_DEBUG` | off | One line per free atom: cache hits, SCF energies, timings. | `rgbi.cpp` |
| `NBO_BOND_FLOOR` | `0.15` | Minority-centre share below which a two-centre NBO candidate is no bond. | `nbo.cpp` |
| `NBO_JSON_DIGITS` | `10` | Significant digits in the NBO JSON, 1 to 20. | `nbo_run.cpp` |
| `NAO_PRENAO_NET` | off | Net-density pre-NAO diagnostic. | `nao.cpp` |
| `NAO_LEGACY_CASCADE` | off | Omit the Rydberg re-naturalisation (step 5), for comparison. | `nao.cpp` |
| `NAO_OWSO_OFF` | off | Skip the occupancy-weighted symmetric orthogonalisation. | `nao.cpp` |
| `NAO_CLASS_SPLIT` | off | Valence and Rydberg NAOs in separate blocks. | `nao.cpp` |
| `NAO_CORE_POOLED` | off | Core, valence and Rydberg in one block per (atom, l) (without `NAO_CLASS_SPLIT`). | `nao.cpp` |
| `NAO_DUMP_CPRE` | off | Dump the AO -> pre-NAO transform (NBO 7 unit 32). | `nao.cpp` |
| `NAO_DUMP_STEP3` | off | Dump the occupancies step 4 inherits. | `nao.cpp` |
| `NAO_DUMP_C` | off | Dump the AO -> NAO transform (NBO 7 unit 33). | `nao.cpp` |

## SALTED descriptors

The three overrides give a descriptor that matches no trained model; they are
for timing only and the run says so.

| Knob | Default | Effect | Source |
| --- | --- | --- | --- |
| `NOSPHERA2_SPLINE_ACCURACY` | `1e-6` | Spline accuracy of the SOAP radial basis. | `geometry_aid.cpp` |
| `NOSPHERA2_MAX_RADIAL` | `6` | Radial channels of the descriptor. | `geometry_aid.cpp` |
| `NOSPHERA2_MAX_ANGULAR` | `12` | Angular order of the descriptor. | `geometry_aid.cpp` |
| `NOSPHERA2_TIME_SOAP` | off | Phase timings of the descriptor and SALTED prediction. | `geometry_aid.cpp`, `SALTED_utilities.cpp` |

## Not knobs: the remaining environment variables

Two settings are still read from the environment, because they are needed
before the option parser runs:

| Variable | Effect |
| --- | --- |
| `NOSPHERA2_HIP_RUNTIME` | File of the HIP runtime library to load, ahead of the search through `ROCM_PATH`, `HIP_PATH` and `/opt/rocm`; the kernel registration opens it before `main()` (`hip_runtime_shim.cpp`). |
| `DEBUG_WAIT` | Wait for a debugger to attach at start-up (`app/debug_utils.h`). |
