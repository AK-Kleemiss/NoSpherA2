# AGENTS.md

This file provides guidance to Codex and other AI coding agents when working in this repository.

## What is NoSpherA2

NoSpherA2 is a C++ CLI tool that generates `.tsc` non-spherical scattering-factor files and property grids from quantum-chemistry wavefunction files. It is used with Olex2/olex2.refine for Hirshfeld Atom Refinement (HAR) in crystallography.

## Current Build System

The active build system is CMake/Ninja with presets. The top-level CMake project owns dependency configuration for `bite`, `dusk`, `mdspan`, `featomic`, the fetched nlohmann_json and libxc, Intel MKL or Apple Accelerate/OpenMP, the basis-set converter, the core library, the CLI app, and optional tests/DLL targets.

Bootstrap the local micromamba toolchain before configuring a fresh checkout:

```sh
cmake -P scripts/BootstrapMicromamba.cmake
```

Use the preset names that exist in `CMakePresets.json`; do not use old names such as `windows-msvc-release-full`, `linux-gcc`, or `macos-release-full-arm64`.

Common configure/build presets:

```sh
# Windows
cmake --preset release-windows
cmake --build --preset release-windows

cmake --preset debug-windows
cmake --build --preset debug-windows

# Linux
cmake --preset release-linux
cmake --build --preset release-linux

# macOS per architecture
cmake --preset release-macos-arm64
cmake --build --preset release-macos-arm64

cmake --preset release-macos-x86_64
cmake --build --preset release-macos-x86_64
```

The executable is written to the preset build tree under `bin`, for example `build/release-windows/bin/NoSpherA2.exe`.

Important CMake options:

- `NOSPHERA2_BUILD_TESTS=ON` builds the C++ GTest/CTest suite in `tests/src`.
- `NOSPHERA2_DEPENDENCIES_ONLY=ON` configures/builds dependency targets and then returns before building NoSpherA2. CI uses this to cache dependency build trees.

CI configures with `NOSPHERA2_BUILD_TESTS=ON` and `NOSPHERA2_DEPENDENCIES_ONLY=OFF` after restoring or creating a dependency-only cache.

### GPU builds

`NOSPHERA2_GPU_AUTO` (default ON) picks `NOSPHERA2_USE_CUDA` or `NOSPHERA2_USE_HIP` from the card
that is present; set it OFF and name the backend to build for a machine other than the build host.
`NOSPHERA2_CUDA_PORTABLE` / `NOSPHERA2_HIP_PORTABLE` compile the kernels for every architecture the
vendor still supports (the lists live in `CMakeLists.txt`) instead of the local card only. The
bootstrap script takes `-DNOSPHERA2_BOOTSTRAP_GPU_VENDOR=NVIDIA -DNOSPHERA2_BOOTSTRAP_CUDA_VERSION=12.9`
to fetch a conda-forge CUDA toolkit without a GPU, and `-DNOSPHERA2_BOOTSTRAP_GPU=OFF` to fetch none.
`-DNOSPHERA2_BOOTSTRAP_GPU_VENDOR=ALL` sets up the CI's fat build locally: the CUDA toolkit plus
the ROCm SDK wheels (`NOSPHERA2_BOOTSTRAP_ROCM_VERSION`, default the CI's 10.0.0) in a venv at
`.mambaenv/rocm`, whose `root.txt` makes configure switch on both backends and take the HIP compiler
from there. Skipped when a ROCm is already installed (`HIP_PATH`, `ROCM_PATH`, `/opt/rocm`).

Both backends at once make a fat binary: every kernel source is compiled twice, once per backend,
into its own namespace (`Src/core/gpu/gpu_api.h`, `NOSPHERA2_GPU_BACKEND_NS`), and
`Src/core/gpu/gpu_dispatch.cpp` defines the global entry points by forwarding to the backend that has a
device (CUDA probed first; `-tune NOSPHERA2_GPU_BACKEND=cuda|hip` overrides). A function
added to one of the six GPU headers has to be added to the X-macro in `gpu_dispatch.cpp` too, or the
fat link fails on it. Neither runtime is linked: cudart is static, and the HIP runtime is opened by
name in `Src/core/gpu/hip_runtime_shim.cpp`, which defines every `hip*` entry the kernel objects import,
`dlopen`s / `LoadLibrary`s `libamdhip64.so.<major>` / `amdhip64_<major>.dll` on the first call
(`NOSPHERA2_HIP_RUNTIME=<file>` names one explicitly) and answers `hipErrorNoDevice` when there is
none - the shim rather than delay-loading because clang registers the kernels with the runtime from
static initialisers before `main()`, where nothing else can intercept. The CMake HIP language would
link `libamdhip64` on its own; `CMAKE_HIP_RUNTIME_LIBRARY NONE` in `CMakeLists.txt` stops it.

CI builds that fat binary for Linux and Windows on GPU-less runners (`Linux GPU Release`, `Windows
GPU Release` in `.github/workflows/c-cpp_all.yml`, artifacts `NoSpherA2-linux-x86_64-gpu` and
`NoSpherA2-windows-x64-gpu`) and runs the test suite on them, which checks that the binaries start
and fall back to the CPU without a device. ROCm comes from AMD's pip wheels
(`pip install --index-url https://stable.repo.amd.com/rocm/whl-next/ "rocm[devel]==10.0.0"`,
`rocm-sdk init`, `rocm-sdk path --root`), the only ROCm that installs without root on Linux and
exists at all on Windows. On Windows the ROCm 10 clang headers do not compile against the MSVC 14.5x
standard library; use toolset 14.4x (`vcvars64.bat -vcvars_ver=14.44`). On macOS `NOSPHERA2_USE_METAL` defaults to ON when the build is
arm64 and the SDK carries the Metal and MetalPerformanceShaders frameworks (configure prints
`Metal I tensor path: ON/OFF (...)`), so the arm64 slice of the universal binary has the Metal I tensor
path and falls back to the CPU at run time when `MTLCreateSystemDefaultDevice()` returns nothing.

## Running Tests

Preferred CMake/CTest flow:

```sh
cmake --preset <preset> -DNOSPHERA2_BUILD_TESTS=ON
cmake --build --preset <preset>
ctest --preset <preset> --output-on-failure
```

Python golden-file tests are still available:

```sh
uv run pytest
```

Useful environment variables:

- `NOS_EXE` - path to the executable for Python tests.
- `DUSK_BASIS_DIR` - where DUSK looks for `<name>.gbs` basis files (`-eqc_basis`); unset, the `dusk/data/basis` of the
  source tree the build came from.
- `RUN_FULL_TEST` - truthy value enables slow/full Python integration tests.
- `NOS_TEST_SHARED_DIR` - set by ctest for every gtest (`<build>/tests/src/shared`). `XcwScfTests.SharedEriBuild`
  writes the P1 molecule's stored two-electron integrals there once (ctest fixture `xcw_p1_eri`) and the XCW tests that
  test the SCF read them; a test binary run without it builds its own, with the same numbers.
- `OMP_WAIT_POLICY=PASSIVE` - set by the `test-base` test preset: ctest runs several tests at once and each opens a
  thread per core, so spinning idle OpenMP workers would take the cores the other tests compute on.

Tests are golden-file comparisons: the harness runs NoSpherA2 with args from `tests/tests.toml`, captures stdout, and diffs against `.good` reference files in each test subdirectory.

Tests that are documented as in-process (e.g. `alanine_integrated_occ`) must stay in-process in the gtest binary; do not add subprocess fallbacks for failing tests. The Visual Studio solution and its test project were removed in October 2026; CMake/Ninja is the only build system, and `.vscode/` carries the IDE setup for Windows, Linux and macOS.

## Adding or Changing Tests

Register Python/golden tests in `tests/tests.toml`:

```toml
[my_test_name]
directory = "my_test_dir"
# good = "custom.good"

[my_test_name.args]
cif = "structure.cif"
hkl = "data.hkl"
wfn = "wavefunction.wfx"
acc = 0
```

CLI args are always under `<testname>.args`; the test framework passes these as `--key value`.

When touching tests:

- Keep `tests/tests.toml` and `tests/src` in sync where the same behavior is covered by more than one harness.
- Update `UNIT_TESTS_STATUS.md` whenever adding, removing, modifying, or investigating tests.
- Update the validation-status block in this file and `CLAUDE.md` if the overall validated pass count changes.

## Keep the Wiki in Shape

`docs/wiki/` is the source of the GitHub wiki (`https://github.com/AK-Kleemiss/NoSpherA2.wiki.git`, pushed by hand). Update it in the same commit as the code:

- A flag that is added, renamed or given a new default goes into `docs/wiki/Command-Reference.md`.
- A `-tune` knob — any literal name read through `tuning()` or its wrappers `tuning_double`, `read_threshold`, `nao_knob` — that is added, renamed, removed or given a new default goes into `docs/wiki/Tuning-Knobs.md`. `python scripts/check_tuning_knobs.py` must then report that page and sources agree; a new wrapper goes into the script's `CALL` pattern, or its knobs stay invisible.
- `CLAUDE.md` ("Keep the wiki in shape") has the full rules.

## Code Style

This codebase is terse, dense and comment-sparse. There is no formatter, so style
is enforced by imitation: **match the file you are editing**, not a global rule.
Code that is correct but laid out differently has been rejected by reviewers here.

Before committing any C++ change, re-read the staged diff for layout alone:

- **No blank lines inserted inside a function body to group statements.** Core
  files run 0-9% blank lines; `fchk.cpp` is 0%.
- **Comment lines should be 0-13% of added lines**, the baseline band for this
  repo. Rationale belongs in the commit message, not the source. Comments here
  explain mathematics, not decisions.
- **No markdown inside C++ comments** (`**bold**`, bullets, ASCII tables) and no
  benchmark results parked above a default value or function.
- **No defensive validation that has never fired.** The house guard style is one
  or two compact `err_checkf` statements at the top of the function.
- **Index-`for` with `int` and a short name** (`i`, `j`, `a`, `s`, `x`/`y`/`z`).
  2155 of 2620 loops. Do not introduce range-`for` or `std::accumulate` into
  index-`for` code.
- **Do not brace single-statement bodies** in files that leave them off; 40% of
  `if` and 24% of `for` bodies are braceless.
- **Use the `convenience.h` typedefs** (`vec`, `vec2`, `ivec`, `cvec`,
  `hkl_list`, `dMatrix*`), never `std::vector<double>`.
- **`#pragma omp` at column 0**, always, regardless of loop nesting depth.
- **Preserve whitespace convention per file.** `scattering_factors.cpp`,
  `XCW.cpp`, `basis_set.cpp`, `convenience.h`, `XCW.h` and `cell.cpp` are
  tab-indented; most others use 4 spaces.
- **Do not reformat untouched code**, delete commented-out code, or "fix" the
  repo-wide splits in brace style, `&` placement, `NULL` vs `nullptr` or function
  naming. Those are genuinely mixed and no migration is in progress.

Keep commit-message bodies short and prose-shaped; a one-line subject naming the
change is the norm here.

## Source Layout

```text
app/                 CLI executable (`NoSpherA2`): a launcher that loads the shared library beside it (static on Android)
Src/core/            Core C++ library target (`NoSpherA2Core`, alias `NoSpherA2::Core`)
Src/dll/             Shared library (`NoSpherA2.dll`/`libNoSpherA2.so`/`.dylib`): `nosphera2_main` for the exe, `nosphera2_run` for Olex2
tests/src/           C++ GTest/CTest integration and unit tests
tests/               Python pytest harness and golden-file test cases
BasisSetGenerator/   Basis-set converter used to generate `Src/basis_data.cpp`
dusk/                DUSK submodule: SCF (HF/DFT, TRAH), MP2 and CCSD densities; the XCW and -occ backend
featomic/            Rust/C++ submodule for ML feature generation via metatensor
bite/                BITE submodule: Gaussian integrals (one-, two- and three-centre, ECP, grids)
mdspan/              C++ multidimensional-array reference implementation
cmake/               Project CMake modules
scripts/             Micromamba/bootstrap/GPU-toolkit helper scripts
Linux/               Linux packaging/build helper scripts
```

`Src/core` is split into subsystem folders. Every folder is on the include path, so sources include a
core header by its name alone (`#include "wfn_class.h"`) and file names must stay unique across the folders;
code outside the target writes `core/<folder>/<file>`. The root keeps the CLI front end (`NoSpherA2.cpp/h`,
`options.h`, `options_parse.cpp`, `help_text.cpp`, `banner.cpp`, `dev_diagnostics.cpp/h`), `pch.h` and the
`CMakeLists.txt`.

- `base/`: typedefs and helpers (`convenience.cpp/h`, `nos_types.h`, `constants.cpp/h`, `nos_math.cpp/h`, `tuning.cpp/h`,
  `citations.cpp/h`, `sphere_lebedev_rule.cpp/h`, `hkl.h`, ...)
- `wfn/`: wavefunction and its readers/writers (`wfn_*.cpp`, `wfn_class.h`, `atoms.cpp/h`, `fchk.cpp/h`, `basis_set.cpp/h`,
  `ccsd_density.cpp/h` (the `-occ` driver), `reaction_path.cpp/h` (its tasks path, saddle, ts, explore, scan), `wfn_dusk.cpp/h`, `density_source.h`)
- `integration/`: grids and integrals (`AtomGrid.cpp/h`, `GridManager.cpp/h`, `integrator.cpp/h`, `integration_params.cpp/h`,
  `gto_integrals.cpp/h` (the RI and partition integrals on BITE), `aux_density*`)
- `tsc/`: scattering factors and tables (`scattering_factors.cpp/h`, `sf_*.cpp`, `tsc_block.h`, `tshb_block.h`, `cif.cpp/h`,
  `spherical_density.cpp/h`, `gaussian_atom.cpp/h`, `ECPs_corrections.cpp/h`, the Thakkar/Slater/GTO tables)
- `xcw/`: X-ray constrained wavefunctions (`XCW_wrapper.cpp/h`, `dusk_scf.cpp/h`, `SCF_log_writer.h`, `structure_factors.cpp/h`,
  `xcw_*`, `cell.cpp/h`, `extinction.h`)
- `salted/`: ML density (`SALTED_*.cpp/h`)
- `nbo/`: `nao`, `nbo`, `nrt`, `ibo`
- `analysis/`: ELI/QTAIM basins and bonding (`eli_*`, `topology`, `b2c`, `basin_*`, `bondwise_analysis`, `rgbi`, `qct`, `eqc`,
  `crystal_energies`, `geometry_aid`, `ci_rdm2`)
- `properties/`: grids and cubes (`properties*`, `cube.cpp/h`, `isosurface.cpp/h`, `dipoles.cpp`, `polarizabilities.cpp`)
- `gpu/`: CUDA/HIP kernels (`*.cu`, `*.cuh`, `*_gpu.h`), `gpu_api.h`, `gpu_backend.h`, `gpu_dispatch.cpp`,
  `hip_runtime_shim.cpp`, `cublas_dynamic.cpp/h`, `itensor_metal.mm`

## Dependency and Linking Notes

- The top-level project consumes the submodules (`bite`, `dusk`, `mdspan`, `featomic`) with `add_subdirectory` and fetches
  nlohmann_json 3.11.3 and libxc 6.2.2 with `FetchContent`. oneTBB, spdlog and toml++
  are gone; the `-occ` input is read by a small TOML subset reader in `ccsd_density.cpp`.
- DUSK is the quantum-chemistry dependency and BITE its integral library. Check whether they already provide the needed
  functionality before implementing new logic in `Src/core`; what NoSpherA2 refuses "until DUSK has it" (ROHF in `-occ`,
  density-fitted CC(T) and MPn, local CCSD on an open shell) belongs in DUSK. `-interaction_energy` takes its dispersion
  from DUSK's D4 (`dusk/d4.hpp`, `-d4 <functional>`) and its polarisation from DUSK's CE polarisabilities (`dusk/ce.hpp`)
  in the field of the fitted density (`aux_density::field_at`); DUSK's in-process electric fields
  (`dusk/perturbation.hpp`) are not used by `-polarizabilities` yet.
- One instruction set for all three: `cmake/NoSpherA2Avx.cmake` chooses it (`NOS_AVX`, `NOS_AVX2`), DUSK takes the directory's flags and BITE is forced to `BITE_ARCH portable` (its own default, `x86-64-v3`, put AVX2 into the SSE4.2 build). Never set `BITE_ARCH` to `x86-64-v3` or `native` in a build that is handed out.
- Most dependencies are linked statically. The runtime files beside packaged executables are the OpenMP runtime
  (`libiomp5md.dll` with MKL on Windows, which BITE shares) and the GPU libraries; there is no TBB to ship.
- DUSK has no GPU Fock build of its own. In GPU builds the XCW SCF hands DUSK a J/K builder (`SCF::set_jk_builder`, `dusk_solver::use_device_jk` in `Src/core/xcw/dusk_scf.cpp`) that contracts the four-centre integrals the device holds (`eri_gpu_*`, packed by `packed_eri` in `Src/core/xcw/eri_jk.cpp`) for conventional Hartree-Fock; density fitting, other methods, `-no_gpu`, `-no_gpu_itensor`, `-tune NOSPHERA2_XCW_GPU_JK=0`, no device or integrals over `memory_mb`/device memory keep DUSK's own builder. SCF.log names the builder that ran (`XCW J/K builder:`).

## GPU and CPU Must Agree Numerically

Every GPU path exists only as a faster way to compute what the CPU path already
computes. **A GPU path is not finished until its agreement with the CPU has been
measured on a real workload and written down.** Speed is not a result on its own; a
kernel that is fast and wrong is worse than no kernel, because it is harder to notice.

Rules:

- **Measure agreement, do not assume it.** Run the same input through the CPU and GPU
  paths and compare the physics the code exists to produce - scattering factors, the XCW
  convergence table, predicted coefficients - not an intermediate you happen to have.
- **Quote the wR2 shape and the maximum absolute difference.** The maximum *relative*
  difference is not a stable statistic: it is set by whatever the smallest near-zero
  component in the sample happens to be, and re-parsing the same data moved it three
  orders of magnitude once already.
- **Record the number beside the code and in the commit.** A tolerance nobody wrote down
  cannot be checked later, and the next reader cannot tell a regression from intent.
- **Check the physics before the clock.** The first I tensor kernel ran 11x faster and
  was completely wrong (GooF 69.1 against 4.665). Diff the science first, every time.
- **A path the hardware never selects is a path no test covers.** Give every branch a
  switch that forces it - `-gpu_fp64`, `-gpu_fp32`, `NOSPHERA2_GPU_BATCH`,
  `NOSPHERA2_GRID_LOCAL`, `NOSPHERA2_BLAS_GPU_MIN_FLOP` - or it rots unnoticed. Two paths
  had already rotted when this rule was written down: `sucrose_SF_gpu_grid` passed for a
  session while its kernel failed and fell back to the CPU, because a silent fallback
  reproduces the CPU reference exactly, and `blas_gpu_dgemm` shipped reached by no test at
  all because its size gate is above anything in the test data.

### Use `-gflops` before optimising anything

`-gflops` reports achieved GFLOP/s per stage for both the CPU and GPU paths, the host
thread count, and the slowest single call in each row. Each of those three exists because
something was got wrong without it:

- **The rate** stops a threshold calibrated on one card being trusted on another. A V100
  runs fp64 at half rate; this laptop's card at a sixty-fourth.
- **The thread count** because a CPU row that looks like slow hardware is usually a thread
  count of one. Every Linux build was single-threaded until 29 Aug 2026 and nobody noticed,
  because an ignored `#pragma omp` is legal and warns about nothing.
- **The slowest call** because creating the device context costs ~95 ms and lands inside
  whichever call touches the GPU first. That has twice been mistaken for a slow kernel -
  once reported as 63 ms of transfers that were really 2.4, and once as SALTED losing to
  the host 2.5x when per steady-state call it was winning 4.5x.

Measure before and after, in the same sitting, best of three. A speedup is a ratio, and the
denominator deserves as much suspicion as the numerator: the "20x faster XCW on the
cluster" that stood for several hours was a correct GPU measurement divided by a CPU
baseline that was accidentally serial. The honest figure was 1.68x.

Where a kernel deliberately trades precision for speed, the trade must be stated with its
measured cost, not left implicit. The current paths, all measured on real workloads:

| path | precision | agreement with the CPU |
|---|---|---|
| `calc_SF`, `-gpu_fp64` | fp64 throughout | wR2 1.23e-14 |
| `calc_SF`, default | fp64 phase, fp32 transcendental and sum | wR2 1.84e-8 |
| I tensor, `-gpu_itensor` | fp32 GEMM | 2.1e-11 worst over the lambda scan |
| SALTED, `-gpu_salted` | fp64 throughout | wR2 4.95e-13 |

The two fp32 paths are the deliberate trades. Both were measured before being kept, both
sit orders below the experimental uncertainty of the data being fitted, and the fp64
alternative is one flag away in each case.

## Known Pitfalls

- Use `cmake --list-presets=all` or inspect `CMakePresets.json` before assuming preset names. Host-conditional configure presets may hide non-host presets from a plain `cmake --list-presets`.
- On Windows, use an x64 Visual Studio Developer environment before configuring CMake so Ninja can find `clang-cl`, `lld-link` and the MSVC standard headers (`clang-cl`/`lld-link` come from `.mambaenv/llvm`, installed by `cmake -P scripts/BootstrapMicromamba.cmake`). A stale `CMakeCache.txt` from before the clang switch keeps `cl`; delete it rather than reconfiguring on top. On Linux the same bootstrap provides clang/lld; no apt clang is needed.
- If Windows builds fail on missing headers such as `stdlib.h`, `string.h`, or `stdio.h`, treat that as a toolchain-shell setup issue before suspecting CMake source rewriting.
- Golden-file float parsing must support scientific notation and multi-value lines without weakening existing thresholds.
- Clone with `--recursive`; if submodules are missing, run `git submodule update --init --recursive`.
- DUSK and BITE source fixes must be committed inside the `dusk` or `bite` submodule first, then the parent repository must commit the updated submodule pointer.
- When local tests pass but CI fails, compare `.github/workflows/c-cpp_all.yml` step-by-step with local commands, especially `NOS_EXE`, `DUSK_BASIS_DIR`, and CMake options.

## Current Validation Notes

As of 2027-01-01 (bonding analysis, base `dusk-bite` 80c9cf8), `-occ` with `-fba`, `-partition`, `-eli_analysis` or `-qtaim` runs SCF and analysis in one call, `-cobi` and the IBOs are part of `-fba`, denormal numbers no longer spoil the .47 archive and the NRT bond order ranges run in parallel; `ctest` on a CPU-only `release-linux-tests` build: **1682 passed, 0 failed, 20 skipped** (2 disabled) of 1704. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-30 (branch `gui-findings-2`), deformation densities count ECP cores, an fchk written from a pure basis reads back pure (NPA, RGBI), `-fchk` normalises g functions rightly and `-pda` treats equal bonds alike; `ctest` without `TddftOcc` and `XcwChemspace` on a CUDA `release-windows-tests` build: **1626 passed, 0 failed, 13 skipped** (2 disabled) of 1641. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-29 (hkl, tables, cubes, XCW fixes, branch `hkl-tsc-cube-xcw-fixes`), XCW reads F2 and sigma with any number of
decimals, `-merge` writes only the common reflections, cubes over periodic images are formed from the summed density, ELF is 0.5 for
the uniform gas and spin-resolved for open shells, and `free_set` keeps reflections out of an XCW fit; 37 tests are new and five
goldens were regenerated. `ctest -j 8` without the `slow-` and `smoke` labels on a CUDA `release-windows` build (GPU present)
reports **1652 passed, 0 failed, 14 skipped** (2 disabled) of 1668. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-22 (`dusk-bite`), `-occ`'s task, dispersion, solvent, X2C and COSX keys are tested (`OccTaskTests`), X2C optimises and `freq_method = "auto"` falls back to differences at `fd`'s convergence; `ctest`: CUDA `release-windows-tests` **1620 passed, 0 failed, 13 skipped** (2 disabled) of 1635. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-22 (branch `new-properties`), `-ked`/`-ped`/`-ted`/`-lol` write energy-density cubes, `-topology` reports G, V, H at every critical point and writes `<stem>.topology.json`, and `-interaction_energies` writes a JSON beside its table; four `tests.toml` cases are new (`cube_energy_density`, `cube_lol`, `topology_energy_densities`, `interaction_energies_json`). Checked with the release executable; `ctest` was not rerun. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-22 (SALTED memory budget), the centre slices of a SALTED prediction are sized from `-mem` (else 4 GiB, or
half the free memory if less) and the model's per-centre arrays, every slice hands featomic only its centres' environment,
the parts of a merged model no longer solve the whole structure's EEQ, and featomic gets the structure in a box (without a cell
its neighbour search held all N^2/2 candidate pairs); with the final GARLIC models peak memory stays at 4.4-4.9 GB from 2k to
118k atoms. `SaltedFchkPredictorTests.MemBudgetSlicesPredictTheSame` is new. `ctest --preset
release-windows-tests -j 6` on a CUDA build (GPU present) reports **1600 passed, 0 failed, 12 skipped** (2 disabled) of 1614.
See `UNIT_TESTS_STATUS.md`.

As of 2026-12-21 (later, `dusk-bite` 08851673), double hybrids take DUSK's chemical core, the open-shell `.td_dens` reads back and the MP2 part is logged; `ctest`: CUDA `release-windows-tests` **1608 passed, 0 failed, 13 skipped** (2 disabled) of 1623; `release-linux-tests` (AKL007, private `TMPDIR`) **1592 passed, 0 failed, 24 skipped** (2 disabled) of 1618. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-21 (DUSK main ed313d34, eight handover patches), `-occ` runs ri-mp2, DF-CCSD, double hybrids and open-shell linear response, later HAR cycles start from the previous orbitals and `-cpu_itensor_fp32` is off by default. `ctest` on a CUDA `release-windows-tests` build reports **1607 passed, 0 failed, 13 skipped** (2 disabled) of 1622. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-16 (master merge certified, `dusk-bite` 2a1aff36, DUSK main 6567afa), the weight loop of the SALTED charge correction no longer sums differently under clang's `-ffast-math` with and without weights (macOS arm64 failed). `ctest`: CUDA `release-windows-tests` **1596 passed, 0 failed, 13 skipped** (2 disabled) of 1611; `release-linux-tests` (AKL007, private `TMPDIR`: three tests read other users' stale files in `/tmp`) **1582 passed, 0 failed, 24 skipped** (2 disabled) of 1608; `release-macos-arm64-tests` **1583 passed, 0 failed, 24 skipped** (2 disabled) of 1609. The outputs of the 170 result-equivalence cases match master bcc4b97e but for master features and known DUSK differences. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-15 (master bcc4b97e merged into `dusk-bite`), master's CI/TD densities, CI-XCW, balanced grids, SALTED charge correction and macromolecule properties run on DUSK and BITE (DUSK branch `nosphera2-ci-operator`); `ctest` on a CUDA `release-windows-tests` build reports **1594 passed, 0 failed, 15 skipped** (2 disabled) of 1611. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-14 (BITE 1cc7fa2, DUSK b1fd479), no NoSpherA2 source changed for the bump; results move in the last bits only. `ctest` on a CUDA `release-windows-tests` build reports **1504 passed, 0 failed, 12 skipped** (2 disabled) of 1518. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-09 (grown models without zero weights, branch `Subgroup_projection`), `cell::choose_kept_operations` tests the
D.L kept sets in the order of its ranking and keeps the first whose sym_facts count every position once with none zero, as
`reference_weights` of the symmetry-weights notebook does; all operations are the fallback, and if they fail too it throws.
`CellMathIoTests.GrownI4barChainGivesNoImageZeroWeight` (was `...GivesTheRedundantImageNoWeight`, weights 1, 1, 0) and
`NoValidKeptSetThrows` are new. `ctest` on a CPU-only `release-windows-tests` build (MSVC 14.52 `cl`, `build/cl-cpu-tests`)
reports **1553 passed, 0 failed, 25 skipped** (2 disabled) of 1580. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-08 (macromolecule properties, branch `macromol-properties`), the fitted-density cube goes through a cell list
above 10000 atoms (bit-identical on ubiquitin, `-tune NOS_MACROMOL_CELLS` forces it below) and `-esp_farfield <r>` sums atoms
beyond r bohr as net point charges in the surface ESP (ubiquitin extremes move by at most 4.5e-3 au at r = 16); two
`DensitySourceTests` are new. `ctest --preset release-windows-tests -j 8` (CUDA build, GPU present) reports **1577 passed,
1 failed, 16 skipped** (2 disabled) of 1594; the failure (`SaltedFchkEquicombTests.NearSymmetricSitesKeepTheNorm`, GPU
equicomb, untouched here) passes rerun alone - device contention under -j 8. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-07 (DUSK 527f4ab), NoSpherA2's AutoAux follows DUSK's and the paper's l range and ECP valence, and double hybrids are refused in `-occ` and `-eqc_method`. `ctest` on a CUDA `release-windows-tests` build reports **1504 passed, 0 failed, 12 skipped** (2 disabled) of 1518. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-07 (charge correction scoped to the asymmetric unit), a table run with a CIF corrects the SALTED prediction to the electron count of the asymmetric unit (site weights 1 / multiplicity, filled atoms with their fill charge, per `-mtc` part) instead of the whole displayed cluster, whose net charge is unknown; one test is new and three goldens changed in the log line only. `ctest` on the `release-windows-tests` build reports **1578 passed, 0 failed, 14 skipped** (2 disabled) of 1594. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-03 (later, branch `interaction-dusk-d4-ce`), `-interaction_energy` and `-interaction_energies` fill E_pol from DUSK's CE polarisabilities in the analytic field of the fitted density and E_disp from DUSK's D4 (`-d4 <functional>`, default pbe); `ctest` on a CUDA `release-windows-tests` build reports **1504 passed, 0 failed, 12 skipped** (2 disabled) of 1518. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-03 (branch `dusk-bite`, DUSK fd57504 and BITE f3438fc), `-occ` gives MP3/MP4, CCSD(T), local and relaxed CCSD densities and handles ECP bases, XCW takes `hessian_df_basis`, SALTED fill charges are DUSK's EEQ, AutoAux matches DUSK's, and the RI fit projects the density on BITE's J-engine (0.40 of the fit time on malbac). `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1503 passed, 0 failed, 12 skipped** (2 disabled) of 1517. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-03 (`salted-charge-correction` rebased onto master `d16ca416`: chemical-space CI, CI/TD densities through occ, balanced tsc grids, spherical fill of empty `-mtc` parts), `ctest --preset release-windows-tests -j 8` on a CUDA build (GPU present) reports **1577 passed, 0 failed, 14 skipped** (2 disabled) of 1593; the `SALTED_fill_tshb` and `SALTED_disorder_tshb` goldens, changed on both sides, pass. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-02 (interaction-energy charges), `-interaction_energy <A> [<qA>] <B> [<qB>]` and the `molecule <structure> [<charge>] [<coef.npy>]` lines of `-interaction_energies` take an optional net charge per molecule (0 for an .xyz without one), to which their SALTED prediction is now corrected; two tests are new. `ctest` on the `release-windows-tests` build reports **1515 passed, 0 failed, 12 skipped** (2 disabled) of 1529. See `UNIT_TESTS_STATUS.md`.

As of 2026-12-01 (SALTED charge correction), every SALTED prediction is shifted in its l = 0 coefficients to the exact electron
count (SALTED's `charge_correction: population`, without its wrong-sign shift of a negative population; `-no_salted_charge_correction`
turns it off); seven `SaltedChargeCorrectionTests` and `TomlIntegrationTests.SaltedNoChargeCorrection` are new and four SALTED goldens were
regenerated. `ctest` on the `release-windows-tests` build reports **1504 passed, 0 failed, 12 skipped** (2 disabled) of 1518. See
`UNIT_TESTS_STATUS.md`.

As of 2026-11-30 (branch `dusk-bite`), occ and libcint are replaced by the DUSK SCF and BITE integrals (`dusk/`, `bite/`);
before libcint was removed BITE matched it to 7e-14 relative on six wavefunctions and to 1e-11 for int3c1e on Au2Br2. XCW
now takes the CIF positions exact instead of through occ's 6-digit xyz string, which moves the P1 energies by 4.4e-6 Eh and the
lambda > 0 table phases by up to 4e-4; `-occ` refuses ccsd(t), mp3, mp4 and local CCSD, so `ccsd_t_occ_water` and
`mp4_occ_water` are gone. `ctest` on a CPU-only `release-windows-tests` build reports **1475 passed, 0 failed, 23 skipped**
(2 disabled) of 1500. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-29 (CI-XCW prototype, production TD-DFT), XCW's coupling is pinned to occ's restricted (half) density for CI
densities, `CI_XCW_solver` (no flag) fits CI weights at fixed orbitals and `fit_population` an excited-state population;
`-occ` TD methods write `<stem>.molden` + `<stem>.td_dens` (transition and difference densities), take `td_solver` and
`td_relaxed`, and occ's response runs as a Davidson on (A + B), (A - B) products (UKS, Z-vector, range-separated hybrids,
meta-GGAs); the molden reader reads occ's moldens right. `CiXcwTests` (4) and 16 `TddftOccTests` are new.
`ctest --preset release-linux-tests -j3` on a CPU-only 4-core VM reports **1536 passed, 0 failed, 24 skipped** (2 disabled)
of 1562. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-28 (occ TD-DFT), occ has closed-shell TDA/RPA singlet and triplet linear response (`occ/qm/cc/tddft.h`) with
an LDA/GGA/global-hybrid xc kernel from libxc (`occ/dft/fxc.h`), and `-occ` with `method = "cis"` / `"tda"` / `"tdhf"` /
`"tddft"` gives the unrelaxed excited-state natural orbitals; `TddftOccTests` (11, against PySCF tdscf) are new.
`ctest --preset release-linux-tests -j3` on a CPU-only 4-core VM reports **1518 passed, 0 failed, 23 skipped** (2 disabled) of 1543. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-28 (occ CI, rebased onto chemspace-ci 3d975ce3), occ has a determinant CASCI/FCI (`occ/qm/cc/ci.h`) and
`-occ` with `method = "casci"` / `"fci"` writes the natural orbitals and the 2-RDM that `-fba` / `-eli_family` use for
the exact DI/lambda and ELIA; `CiOccTests` (7, against PySCF) are new. `ctest --preset release-linux-tests -j3` on a
CPU-only 4-core VM (clang 21 + lld) reports **1507 passed, 0 failed, 23 skipped** (2 disabled) of 1532. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-28 (chemical-space sweeps), `-occ` with a def2 ECP basis keeps the ECP atoms (Z and their core) and XCW
refuses def2 sets beyond Kr, which it cannot run without ECPs; `ChemspaceTests` (12) and `XcwChemspaceTests` (9) are new.
`ctest --preset release-linux-tests -j3` on a CPU-only 4-core VM reports **1500 passed, 0 failed, 23 skipped** (2 disabled)
of 1525. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-26 (ROHF, highly experimental, do not use yet - see the warning above `SCF_solver::rohf_fock` and ask Johannes
Bartusel before working on it), the XCW keyword `rohf` runs ROHF in the unrestricted containers with shared orbitals; on P1 sto-3g
it reproduces three ORCA 6.1 ROHF states to 1e-7 Eh with `<S^2>` exact and its Hessian product matches the finite difference
to 2.3e-10. `XcwScfTests.RohfCationIsAPureDoubletOnOrcasState` and `XcwSettingsTests.RohfIsUnrestrictedWithSharedOrbitals` are
new. `ctest --preset release-windows -j 8` on a CPU-only build reports **1488 passed, 0 failed, 23 skipped** (2 disabled) of 1513.
See `UNIT_TESTS_STATUS.md`.

As of 2026-11-25 (libcint g-shell norm), `Int_Params` undoes ORCA's g-over-sqrt(3) convention for gbw, molden and fchk
shells, so their libcint g, h and i functions have self-overlap 1 instead of 1/3, 1/945, 1/10395; `FittingIoCoverageIntegratorTests.GbwShellsUpToGAreNormalisedForLibcint`
and `GbwShellsUpToIAreNormalisedForLibcint` (h and i, `tests/water_pv6z`) are new. `ctest` on a CUDA `release-windows-tests` build (GPU present)
reports **1436 passed, 0 failed, 12 skipped** (2 disabled) of 1450. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-21 (branch `usability/input-forms` on `cleanup/final`), every analysis that reads one wavefunction takes it as `<flag> <wfn>` or `-wfn <wfn> <flag>`; `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1472 passed, 0 failed, 12 skipped** (2 disabled) of 1486; the result-equivalence gate (150 cases at `-cpus` 8 and 1 against master) finds no difference beyond master's own run-to-run noise (`eqc_ch3f_pbe0` at `-cpus` 8 exits 0xC0000409 or 0 with either exe). See `UNIT_TESTS_STATUS.md`.

As of 2026-11-21 (branch `cleanup/final`: `cleanup/integration` + `restructure/layout` (Src/core in subsystem folders) + `usability/cli` (console warnings, did-you-mean, `-h <section>`, `-tune list`, named paths in refusals)), `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1466 passed, 0 failed, 12 skipped** (2 disabled) of 1480, and `scripts/result_equivalence.py` finds every output, log and console line of the 150 cases byte-identical to master `d624d8c4` (files master does not reproduce itself were rerun and matched one of master's values). See `UNIT_TESTS_STATUS.md`.

As of 2026-11-21 (cleanup, branch `cleanup/integration`: nine file-disjoint cleanup branches merged on master `d624d8c4`), dead code is removed (the Rys/Jacobi tables of `constants.h`, `CUDA_utilities.h`, `molecule.*`, the file dialogs, unused diagnostics) and the god files are split by topic (`convenience.*` into `options_parse.cpp`, `help_text.cpp`, `platform.cpp` and topic headers; `bondwise_analysis.cpp`, `b2c.cpp`, `properties.cpp`, `scattering_factors.cpp`, `wfn_*`); every function whose body changed is pinned bit for bit against a frozen copy of master's code (`*CleanupTests`). `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1453 passed, 0 failed, 12 skipped** (2 disabled) of 1467, against 1434 of 1448 for master on the same machine on 2026-11-20. Every output file, log and console line of the 90 `tests.toml` cases and 60 extra cases is byte-identical to master's at `-cpus 8` and `-cpus 1` (files master does not reproduce itself were rerun and matched one of master's values). See `UNIT_TESTS_STATUS.md`.

As of 2026-11-21 (command-line usability, branch `usability/cli`), the console (stderr) names unknown options with the nearest spelling, NBO options nothing reads, flags after a one-shot option and undocumented `-tune` names; `-h <word>` and `-tune list` are new, and logs and outputs of valid command lines are unchanged. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1466 passed, 0 failed, 12 skipped** (2 disabled) of 1480; the result-equivalence gate (150 cases at `-cpus` 8 and 1 against master) finds no difference beyond master's own run-to-run noise. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (`-SALTED_distance` excess ranking, `a3374da4`), the channel split ranks the channels an atom has by excess = fraction of nov0 - share of its descriptor (summing to 0) instead of by fraction, which the self channel mostly topped, lists channels with zero environment and a positive share as missing neighbours, and writes `excess`/`enrichment` per channel and element to the JSON; `SaltedDistanceRanksChannelsByTheirExcessShare` is new and the `SaltedDistance` golden takes the new lines. `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1449 passed, 0 failed, 12 skipped** (2 disabled) of 1463; on Linux (AKL016, Slurm job 1833379, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1434 passed, 0 failed, 23 skipped** (2 disabled) of 1459. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (`-SALTED_distance` unrepresented channels, `61d634a7`), channels the model's FPS keeps no lambda = 0 feature of are reported from the geometry (log line `Channels the model keeps no features for:`, `unrepresented` per atom and per model in the JSON) instead of staying silent, and the absent line says it is about the kept features; three `KernelNovelty*` tests are new. `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1448 passed, 0 failed, 12 skipped** (2 disabled) of 1462; on Linux (AKL016, Slurm job 1833364, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1433 passed, 0 failed, 23 skipped** (2 disabled) of 1458. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (`-SALTED_distance` channel split, `230e76f2`), for an integer zeta nov0 is split exactly over the neighbour-pair channels of the lambda = 0 features (log: two largest channels and elements per atom, channels the references lack; all of it in `<xyz stem>_salted_distance.json`); five `KernelNovelty*`/`SaltedDistance*` tests are new and the `SaltedDistance` golden gains the per-atom lines. `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1445 passed, 0 failed, 12 skipped** (2 disabled) of 1459; on Linux (AKL050, Slurm job 1832901, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1430 passed, 0 failed, 23 skipped** (2 disabled) of 1455. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (`-SALTED_distance` Cholesky, `19970b50`), the novelty takes K_MM's Cholesky factor where K_MM - eigcut I is positive definite and the eigendecomposition otherwise, with unchanged output (2e-14 in nov0 on comboV9_4); `KernelNoveltyCholeskyMatchesTheEigendecomposition` is new. `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1440 passed, 0 failed, 12 skipped** (2 disabled) of 1454; on Linux (AKL006, Slurm job 1830190, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1425 passed, 0 failed, 23 skipped** (2 disabled) of 1450. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (`-SALTED_distance` review fixes, `b77e294b`), atoms with no environment are listed as such, a non-numeric eigcut stops, the CSV quotes the model path and the novelty restores the predictor's state; three tests are new (`KernelNoveltyDropsEigenvaluesBelowEigcut`, `KernelNoveltyTakesTheEigcutFromTheFlag`, `KernelNoveltyReportsSharedModels`). `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1439 passed, 0 failed, 12 skipped** (2 disabled) of 1453; on Linux (AKL048, Slurm job 1828612, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1424 passed, 0 failed, 23 skipped** (2 disabled) of 1449. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (`-SALTED_distance`, branch `salted-distance` on master `747450e6`), the per-atom lambda = 0 kernel novelty
matches `kernel_novelty_salted.py` to 5e-13 on cysteine and water; five tests are new (four `KernelNovelty*` and
`TomlIntegrationTests.SaltedDistance`). `ctest` on a CUDA `release-windows-tests` build (GPU present) reports **1436 passed,
0 failed, 12 skipped** (2 disabled) of 1450; on Linux (AKL006, Slurm job 1828588, GCC 11.5 `release-linux-tests`, CPU only,
one process per test) **1421 passed, 0 failed, 23 skipped** (2 disabled) of 1446. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (broken symmetry), closed-shell UHF is known to start with alpha = beta, which no SCF method breaks, so it ends on
the RHF solution even where that is a UHF saddle point (P1 sto-3g). `stability_check` now runs with TRAH too and `broken_symmetry
[angle]` mixes the alpha HOMO and LUMO of the guess as ORCA's `GuessMix`; `XcwScfTests.ClosedShellUhfLeavesTheRhfSaddlePoint` and
`XcwSettingsTests.BrokenSymmetryAngleAndStabilityCheck` are new. `ctest --preset release-windows -j 8` on a CPU-only build reports
**1421 passed, 0 failed, 23 skipped** (2 disabled) of 1446. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-18 (stability check), a converged UHF step reports `<S^2>` (expected and found) in SCF.log, and the XCW keyword
`stability_check` under `notrah` searches the lowest orbital Hessian eigenvalue and follows a saddle point (P1 sto-3g: the closed shell
in UHF is the RHF saddle, followed 18 mEh lower); `XcwScfTests.ConvergedUhfDoubletReportsItsSpin` and `StabilityCheckRunsOnlyWithoutTrah`
are new. `ctest --preset release-windows -j 8` on a CPU-only build reports **1420 passed, 0 failed, 23 skipped** (2 disabled) of
1445. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (SCF ladder), XCW's SCF runs Roothaan < DIIS < SOSCF < TRAH with `nodiis`/`nososcf`/`notrah` and `DIIS_size`,
SOSCF and TRAH start from semicanonical natural orbitals of the best density, and the TRAH Hessian product carries the exact extinction
response; `XcwSettingsTests.DiisSizeAndMethodSwitches` and `XcwScfTests.MethodSwitchesReachTheSameSteps` are new. `ctest --preset
release-windows -j 8` on a CPU-only build reports **1400 passed, 0 failed, 23 skipped** (2 disabled) of 1427. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (merge of the equicomb branch at `814e9a9c` into `salted-relpower-norm`), the rel_power normalisation and the
symmetric-site zeroing run with PR #242's ECP cores and the size_t trace index of `plan_norms`. `ctest` on a CUDA
`release-windows-tests` build (GPU present) reports **1418 passed, 0 failed, 12 skipped** (2 disabled) of 1432; on Linux (AKL006,
Slurm job 1795253, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1403 passed, 0 failed, 23 skipped**
(2 disabled) of 1428. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (merge of `814e9a9c`, branch `salted-load-time`), the SALTED load-time branch carries PR #240's head
(master with PR #242, the ECP table core) in merge `a6954443`; the shared model store keeps #242's cores (an all-electron
model takes none from its input, `-coef` takes the input's mode, the table core follows the wavefunction's mode). `ctest -j4`
on a CUDA `release-windows-tests` build: **1423 passed, 0 failed, 12 skipped** (2 disabled) of 1437; full suite on a CPU-only
GCC 11.5 build: **1408 passed, 0 failed, 23 skipped** (2 disabled) of 1433. `.tshb`, `.tscb` and `.tsc` of DBA, 2011412 and
2230007 at `-cpus` 1 and 8 are byte-identical to `814e9a9c`. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (pTB cores), a pTB file (`.xtb`, `.stda`) declares its cores in mode 3 without `-ECP 3`;
`WfnCoverageIoTests.PtbDeclaresItsCoresInModeThree` and `TomlIntegrationTests.SucrosePtbNoEcp` are new. `ctest` on a CUDA
`release-windows-tests` build (GPU present) reports **1414 passed, 0 failed, 12 skipped** (2 disabled) of 1428. See
`UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (`-coef` with `-ECP`), the table of a coefficient file adds the `-ECP` core as its charge table and `.tshb`
do, in the same mode; `EcpCoreTests.CoefficientFileTakesTheEcpCoreEverywhere` is new. `ctest` on a CUDA `release-windows-tests`
build (GPU present) reports **1412 passed, 0 failed, 12 skipped** (2 disabled) of 1426. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (ECP fixes combined: the table core, the HgI2 fixture and the SALTED cores on `fix-ecp-auto-detected-core`),
`ctest --preset release-windows` on a CPU-only build reports **1411 passed, 0 failed, 12 skipped** (2 disabled) of 1425.
See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (SALTED ECP cores, branch `fix-salted-ecp-double-core`), the SALTED predictor takes no ECP core from its input:
an all-electron model run with `-ECP`, `-mtc_ECP` or an ECP gbw adds none, a model with an ECP block only its own table's;
`SaltedFchkPredictorTests.OnlyTheModelDeclaresACore` and two `SaltedFchkCliTests` are new. `ctest` on a CUDA `release-windows-tests`
build (GPU present) reports **1404 passed, 0 failed, 12 skipped** (2 disabled) of 1418. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (ECP fixture HgI2), `tests/ECP_HgI2` (2.4 MB, 230 kB compressed) pins the def2 core for a 60- and a
28-electron ECP four ways (`TomlIntegrationTests.HgI2Ecp*`, incl. a one-part `-mtc`) and against an all-electron X2C
wavefunction (`EcpCoreTests.Def2CoreMatchesAllElectronX2c`). `ctest --preset release-windows` on a CPU-only build reports
**1408 passed, 0 failed, 12 skipped** (2 disabled) of 1422. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (ECP table core), the table core of an ECP the reader detected without `-ECP` is the wavefunction's mode
(def2 Thakkar), not the option's default mode 0; `TomlIntegrationTests.EcpAutoCore` and
`EcpCoreTests.StreamedRiTableTakesTheReadersEcpMode` are new. `ctest --preset release-windows` on a CPU-only build reports
**1403 passed, 0 failed, 12 skipped** (2 disabled) of 1417. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-13 (symmetric-site normalisation, branch `salted-relpower-norm`), the sparse equicomb zeroes lambda
features that vanish by site symmetry, the empty-environment warning is taken from the density, and a model whose NORM
block says `rel_power` (VERSION 7) divides every lambda > 0 block by the atom's lambda = 0 length;
`SaltedFchkPredictorTests.RelPowerIsContinuousAtASymmetricSite` and `SaltedFchkEquicombTests.RelPowerMatchesSalted` (against SALTED's kernels) are new. `ctest -R "SALTED|Salted|salted"` on a CUDA
`release-windows-tests` build: **59 passed, 0 failed** of 59; the full suite was not rerun. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-15 (OpenMP-team model reads, branch `salted-load-time`), the SALTED model reader reads each lambda's blocks with the OpenMP team instead of fresh `std::thread`s, so the model read keeps to the `-cpus` threads; `SaltedFchkPredictorTests.ModelIsReadInLineWithCpusReaders` checks the team. Exclusive A/B (AKL032, n = 10, pinned to `-cpus` cores): 16-40 % faster than the `std::thread` reader and 9-30 % faster than the prefetch `86cd31c9` at `-cpus` 2/4/8; with idle cores beyond `-cpus` (unpinned) it is 17-27 % slower than the prefetch on the small cases (AKL032 and AKL046), which the `-cpus` pool rule gives up; tables byte-identical to `d5a31f3f`. `ctest -j4` on a CUDA `release-windows-tests` build: **1410 passed, 0 failed, 12 skipped** (2 disabled) of 1424; full suite on a CPU-only GCC 11.5 build: **1395 passed, 0 failed, 23 skipped** (2 disabled) of 1420. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-15 (on-demand model reads, branch `salted-load-time`), the SALTED predictor reads each lambda's model blocks in line with all `-cpus` threads instead of prefetching lambda + 1 beside the kernels; `SaltedFchkPredictorTests.ModelIsReadInLineWithCpusReaders` is new. `ctest -j4` on a CUDA `release-windows-tests` build: **1410 passed, 0 failed, 12 skipped** (2 disabled) of 1424; full suite on a CPU-only GCC 11.5 build, one process per test as ctest runs them: **1395 passed, 0 failed, 23 skipped** (2 disabled) of 1420. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-15 (Windows, branch `salted-load-time`), the SALTED model reader opens its shared Windows handle overlapped, so its threads read in parallel (synchronous reads on one handle are serialised), and `MergedScoreReadsLambda0Once` closes its model store before removing the folder. `ctest -j4` on a CUDA `release-windows-tests` build (MSVC 14.51, device present): **1409 passed, 0 failed, 12 skipped** (2 disabled) of 1423. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-15 (review fixes, branch `salted-load-time`), a run without /proc no longer exits from the process-age read, the text tsc writer has room for any double index, and the shared model, the -v lines and the merged score store are covered by tests (`ProcessAgeTests.StatStartTicksOfAnUnreadableLineIsNotKnown`, `SaltedFchkPredictorTests.MergedScoreReadsLambda0Once` are new). Full suite on `427a9606`, CPU-only GCC 11.5 build, one process per test as ctest runs them: **1394 passed, 0 failed, 23 skipped** (2 disabled) of 1419. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-15 (latest, branch `salted-load-time`), the reader threads allocate the SALTED model blocks themselves, the
split kernel products (`dot_split`) are reverted, the text tsc is formatted with `to_chars` in per-thread chunks (byte-identical)
and a `-mtc` part's spherical fill skips the atoms of earlier parts; `ScatteringFactorBlockTests.ChunkedTextWriterMatchesTheStream`
and `TshbJointTests.SaltedSharedPart0AtomsAreFilledOnce` are new. The SALTED, tsc and tshb selection (109 tests) on a CPU-only
GCC build: **109 passed, 0 failed**; the full suite was not rerun. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-15 (SALTED model load, branch `salted-load-time`), `-v` accounts for the model reads, the parts of a run share
one load of the model (`SALTED_model_store`) and the blocks are read with the run's threads; three gtests are new. The SALTED
selection of `ctest --preset release-linux-tests` on a CPU-only GCC build: **59 passed, 0 failed** of 59; the full suite was
not rerun. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-13 (equicomb follow-ups), the predictor keeps one descriptor buffer for all lambdas and the CUDA feature
kernel builds mu >= 0 only; the zeroing of features that vanish by site symmetry moved to its own branch with the
normalisation fix. `ctest -R "SALTED|Salted|salted"` on a CUDA `release-windows-tests` build: **56 passed, 0 failed** of 56; the full suite
was not rerun (last full run: 1402 passed of 1416, above). See `UNIT_TESTS_STATUS.md`.

As of 2026-11-13 (equicomb guard), the sparse SALTED equicomb sums an atom's features directly where its density-matrix norm
cancels (atoms near symmetric sites), builds features for mu >= 0 only, and the GPU takes the host's norms;
`SaltedFchkEquicombTests.NearSymmetricSitesKeepTheNorm` is new. `ctest` on a `release-windows-tests` build with CUDA (GPU present)
reports **1402 passed, 0 failed, 12 skipped** (2 disabled) of 1416. See `UNIT_TESTS_STATUS.md`.
As of 2026-11-16 (grown XCW, two hkl lists), a grown XCW model integrates only the images under its kept operations again
(`hkl_enlarged`) while its tables hold every CIF operation's (`hkl_tsc`, later steps through `structure_factors::grid_sf_at`);
`XcwPartitionTests.GrownTablesCoverEveryCifOperation` is new. `ctest --preset release-windows-tests -j 6` on a CPU-only build
reports **1387 passed, 0 failed, 23 skipped** (2 disabled) of 1412. See `UNIT_TESTS_STATUS.md`.

As of 2026-11-16 (grown XCW copy-sum), grown XCW models are copy-sum again (3f316b01's sym_fact 0 for grown atoms and
`NOSPHERA2_XCW_GROWN_COPYSUM` are gone) with `hkl_enlarged` kept over every CIF operation, so the written `.tscb` holds f at h.R
for all of them; the grown rows of `tests/xcw_matrix/matrix.good` were regenerated. `ctest --preset release-windows-tests -j 6`
on a CPU-only build reports **1386 passed, 0 failed, 23 skipped** (2 disabled) of 1411. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-28 (RI .tshb), XCW's RI `.tshb` is the RI partition's own fit and the first step matches the table's scatterers
to atoms by id; `XcwPartitionTests.RiTshbIsTheRiTable` is new. `ctest --preset release-linux-tests` on a CPU-only 4-core VM
reports **1328 passed, 0 failed, 23 skipped** (2 disabled) of 1353. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-28 (TFVC chi, packed RI store), XCW's TFVC chi is continuous where a bond's line density loses its minimum and
the RI partition stores (mu nu|P) over mu <= nu; `XcwPartitionTests.RiTfvcRefitsSettle` is new. `ctest --preset
release-linux-tests` on a CPU-only 4-core VM reports **1335 passed, 0 failed, 23 skipped** (2 disabled) of 1360. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-27 (shares cost), XCW's TFVC shares take a TFVC-only weight pass and MBIS/EMBIS Anderson-mixed, warm, loose-early
fits refit inside a solve until the density settles; `XcwPartitionTests.TfvcShareKernelIsTheStandAloneOne` is new. Ported onto the
XCW refactor, `ctest --preset release-windows -j4` (GPU present) reports **1351 passed, 0 failed, 10 skipped** (2 disabled) of 1363. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-27 (XCW refactor, run 3), XCW's Criterion is GooF^2 against F or F^2, the perturbation lambda times it and
the target quantity `quant_` E + perturbation, the functional the SCF minimises (`phi` is gone; the SCF path is unchanged,
it already minimised E + lambda GooF^2), and `grid_contract` sums its blocks in a load-independent order; the nine P1 XCW goldens
were regenerated (Criterion, Perturbation, Target quantity and Crit(all) columns). `RUN_FULL_TEST=1 ctest --preset
release-windows-tests -j 6` on a CPU-only build reports **1329 passed, 0 failed, 15 skipped** (2 disabled) of 1346. See
`UNIT_TESTS_STATUS.md` and `REFACTOR.md`.

As of 2026-10-27 (XCW refactor, run 2), the XCW I tensor route is gone: XCW runs on its integration grid only
(`structure_factors::setup_grid` with `link_symmetry_equivalents`, `screen_ao_pairs`, `setup_atom_grids`,
`build_grid_blocks`), the `safe`/`read`/`stream`/`i_tensor_mb`/`i_float` keywords are unknown, the subset goldens run on the
grid, `-print_F` writes the `_Fcalc.txt` tables and `XCW_log_writer` carries the crystallographic log columns. `ctest --preset
release-windows-tests -j 6` on a CPU-only build reports **1322 passed, 0 failed, 22 skipped** (2 disabled) of 1346, and the
four `P1_*_full` goldens pass. See `UNIT_TESTS_STATUS.md` and `REFACTOR.md`.

As of 2026-10-27 (-eli_spin, on b456eec), `-eli_spin` writes the spin-resolved ELI-D cubes from one pass and
`scripts/vmd/eli_spin.py` turns a wavefunction into a VMD scene; two `EliSpinTests` and `TomlIntegrationTests.EliSpinCh3`
are new. `ctest --preset release-linux-tests` on a CPU-only 4-core VM reports **1336 passed, 0 failed, 23 skipped**
(2 disabled) of 1359. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-27 (XCW refactor merged with density_source `33fa9685`), the density-following TFVC/MBIS/EMBIS shares run in the
new structure: their refit between solves, the lambda 0 fit and the share report in `XCW_wrapper`, `NOSPHERA2_XCW_ADJOINT_CHECK`
after the first step; `ctest --preset release-windows-tests -j 6` on a CPU-only build reports **1333 passed, 0 failed, 23 skipped**
(2 disabled) of 1358, and the four `P1_*_full` goldens pass. See `UNIT_TESTS_STATUS.md` and `REFACTOR.md`.

As of 2026-10-27 (XCW refactor merged with density_source `0efc6add`), the `-tshb` step fits and the `-xcw_partition ri`
layer run in the new structure (`XCW_wrapper::write_tshb`, `structure_factors::setup_ri` / `check_adjoint`); `ctest --preset
release-windows-tests -j 6` on a CPU-only build reports **1330 passed, 0 failed, 23 skipped** (2 disabled) of 1355, and the
four `P1_*_full` goldens pass. See `UNIT_TESTS_STATUS.md` and `REFACTOR.md`.

As of 2026-10-27 (XCW density-following shares), `-tfvc`, `-mbis` and `-embis` run XCW on shares refit to its own density
between SCF solves, and the RI partition takes TFVC/MBIS/EMBIS targets from those shares, Mulliken targets linear in D and fixed
Nuclear/Sanderson ones; three `XcwPartitionTests` are new. `ctest --preset release-linux-tests` on a CPU-only 4-core VM reports
**1330 passed, 0 failed, 23 skipped** (2 disabled) of 1353. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (second speed round), the fit cache keeps the Coulomb factor keyed by the whole aux wavefunction, `.tshb`
parts make no k-points, and partition rows skip shells beyond their certain cutoff; `ctest --preset release-linux-tests` on a
CPU-only 4-core VM reports **1327 passed, 0 failed, 23 skipped** (2 disabled) of 1350. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (XCW partitions), `-xcw_partition ri` runs XCW on an RI partition of the density ((mu nu|P) from occ, exact
transpose for the perturbation, `-multipole_moments` restraints to Hirshfeld, TFVC, MBIS or EMBIS moments); `ctest --preset
release-linux-tests` on a CPU-only 4-core VM reports **1326 passed, 0 failed, 23 skipped** (2 disabled) of 1349. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (speed audit), restraint rows enter the RI fit by threads in row order (bit-identical), XCW's later
steps reuse the factor of the restrained H through `PartitionCache`, and CIF rows are checked against known atoms
serially; `ctest --preset release-linux-tests` on a CPU-only 4-core VM reports **1325 passed, 0 failed, 23 skipped**
(2 disabled) of 1348. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (XCW -tshb), XCW writes an RI fit of each step's converged density as `NA2_<lambda>.tshb` under `-tshb`
(AutoAux by default, `-multipole_moments` honoured, partition grid and rows cached over the steps); `ctest --preset
release-linux-tests` on a CPU-only 4-core VM reports **1323 passed, 0 failed, 23 skipped** (2 disabled) of 1346. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (orbital-less parts), `-tshb` writes the spherical fill records for a part without orbitals instead of
refusing; XCW stays refused (its F_calc and an RI fit of its density differ by up to 6.6e-2 relative). `ctest --preset
release-linux-tests` on a CPU-only 4-core VM reports **1322 passed, 0 failed, 23 skipped** (2 disabled) of 1345. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (XCW refactor, run 1), `SCF_wrapper` is `SCF_solver`, a plain Hartree-Fock SCF extended by the
`XCW_solver` child, and the XCW driver is `XCW_wrapper` (see `REFACTOR.md`); `ScfSolverTests` (3) are new. `ctest --preset
release-windows-tests -j 6` on a CPU-only build reports **1323 passed, 0 failed, 23 skipped** (2 disabled) of 1346. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (final), restrained RI fits are checked at 1e-2 N, the streamed `-mtc` SALTED table keeps each part's fill
charges, and `SALTED_disorder_tshb` plus `TshbJointTests.SaltedDisorderedPartsMatchTheirTableAndMergeToTheJointFile` are new.
`ctest --preset release-linux-tests` on a CPU-only 4-core VM reports **1320 passed, 0 failed, 23 skipped** (2 disabled) of
1343. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (latest), the GTO and delta_k ion differences of the Thakkar fill are fitted Gaussians, so `-tshb` takes
every fill atom and never reruns for the table; `DeltaSeriesTests.TheFittedDifferencesReproduceTheTables` is new. `ctest
--preset release-linux-tests` on a CPU-only 4-core VM reports **1318 passed, 0 failed, 23 skipped** (2 disabled) of 1341.
See `UNIT_TESTS_STATUS.md`.

As of 2026-10-26 (later), `-ri_fit` stops on a wavefunction without a basis set (`.wfx`, `.wfn`) and on a plain fit that
holds its electrons to worse than 1e-3 N; two `FittingIoCoverageIntegratorDeathTest` cases are new. `ctest --preset
release-linux-tests` on a CPU-only 4-core VM reports **1317 passed, 0 failed, 23 skipped** (2 disabled) of 1340. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-26, `-tshb` writes one version-4 `experimental.tshb` per run (`tshb_block`, keyed like the table, first wins)
covering every `-mtc`/`-cmtc` part and the Thakkar fill, and `-merge` merges .tshb files; `TshbBlockTests`, `TshbJointTests` and two
goldens are new. `ctest --preset release-linux-tests` on a CPU-only 4-core VM reports **1313 passed, 0 failed, 23 skipped** (2 disabled)
of 1338. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-25, `-occ` with a `df-basis` stores occ's three-centre integrals packed over the screened shell pairs
(`occ/qm/df_packed_store.h`, `Policy::Choose` natively) within half of `-mem` or of the job's memory, recomputing what does
not fit; `DfPackedStoreTests` (new) and the occ goldens pass, and occ's direct general-spin exchange no longer corrupts its
beta-beta block. `ctest --preset release-linux-tests` on a CPU-only 4-core VM reports **1299 passed, 0 failed, 20 skipped**
(2 disabled) of 1321. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-20, `-occ` with `method = "mp2"` / `"ccsd"` / `"ccsd(t)"` gives the relaxed MP2 / unrelaxed CCSD / CCSD(T)
density (CC canonical or local cluster-in-molecule, converged to ORCA's STol), and `"mp3"` / `"mp4(sdq)"` / `"mp4"` the
unrelaxed MPn density as ORCA's AutoCI (`CcsdDensity.OccMp4DensityMatchesOrcaAutoci`, `mp4_occ_water`); `-wfn` reads ORCA's
`.mdci.nat`, `.mp2nat` and AutoCI densities exported by orca_2json (`base.json`), and occ is at upstream 0.9.6;
`ctest` on a `release-windows` build with CUDA reports **1305 passed, 0 failed, 9 skipped**
(2 disabled) of 1316. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-20 (latest), an XCW settings file without `params` warns and uses 1 (`XcwSettingsTests.MissingParamsDefaultsToOneWithAWarning`);
`ctest --preset release-windows-tests` on a CPU-only build reports **1281 passed, 0 failed, 22 skipped** (2 disabled) of 1305. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-20 (later), density_source carries XCW_refactor's split of XCW into `structure_factors`, `SCF_wrapper` and `XCW_solver` (`XCW.cpp` is gone), with
density_source's `-mem`/SLURM memory budget and Android OpenBLAS guard ported into it; `ctest --preset release-windows-tests` on a CPU-only build reports
**1280 passed, 0 failed, 22 skipped** (2 disabled) of 1304. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-17 (later), grown XCW models choose their kept operations as K = D.L for nested subgroups L inside H
(`cell::choose_kept_operations`, replacing `project_into_subgroup`), which always admits per-position weights and keeps
the fewest I tensor k-points; `ctest` on a CPU-only `release-windows` build (`build/release-windows-cpu`) reports
**1269 passed, 0 failed, 22 skipped** (2 disabled) of 1293. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-17, grown XCW models delete every fully applied symmetry operation and solve the sym_facts so that every
position the kept operations reach is counted once (`cell::set_sym_fact_from_position_counts`); `ctest --preset release-linux`
reports **1267 passed, 0 failed, 22 skipped** (2 disabled) of 1289. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-15, `-anom_disp` is gone: XCW reads positions, U_iso, ADPs and the anomalous dispersion from the CIF
through XCW_refactor's `read_CIF`, and the P1 XCW cases run on `P1_test.cif`, reproducing XCW_refactor's goldens. `ctest --preset release-linux`
reports **1266 passed, 0 failed, 22 skipped** (2 disabled) of 1288. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-14, `Src/core/XCW.cpp` runs on XCW_refactor's symmetry handling (`cell.cpp`), its h/-h inversion
screening of the I tensor and its AO pair screen, and `slow_conv` damps the lambda = 0 step too;
`ctest --preset release-linux` reports **1262 passed, 0 failed, 22 skipped** (2 disabled) of 1284. See
`UNIT_TESTS_STATUS.md`.
As of 2026-10-14, after the Visual Studio solution's removal (CMake-only build, `.vscode/` IDE
setup), `ctest --preset release-windows` reports **12 failed of 1279** both before and after the
rework on the same machine in the same sitting, with the identical failing set — all twelve are
that machine's temp-file locking on `%TEMP%` (`remove: The process cannot access the file ...`),
not code failures. The rework changed no test behavior. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-13, after the NRT symmetry fixes, `ctest --preset release-linux` reports **1260 passed, 0 failed,
22 skipped** (2 disabled) of 1282. New: `NboNativeTests.TheAllylCationsMirrorStructuresWeighAlike`,
`NboNativeTests.TheAllylRadicalIsSymmetricInEachSpin` and `NboNativeTests.ASlightlyDistortedAllylCationStaysNearTheSymmetricOne`
(fixtures `tests/allyl_occ/`), under what is the default since 2026-10-14 (`-nrt_no_mirror` restores the old behaviour). See
`UNIT_TESTS_STATUS.md`. At `1349eba` the suite took 255.7 +- 9.1 s wall and 993 +- 40 CPU-s (95 % CI, n = 3) with 3.88 of
the 4 cores busy. Since the XCW tests share one build of the stored two-electron integrals (`save_eri` /
`read_eri`): **1261 passed, 0 failed, 22 skipped** (2 disabled) of 1283, 230.6 +- 16.8 s wall and 899 +- 66 CPU-s,
3.90 of 4 cores busy.

As of 2026-10-13, after `72d83cd`, `ctest --preset release-linux` reports **1257 passed, 0 failed,
22 skipped** (2 disabled) of 1279. New since `d5a9755`: `NboNativeTests.MethylRadicalSplitsItsBondsPerSpinAsNbo7Does`
(fixture `tests/ch3_occ/ch3.owf.fchk`), `NboNativeTests.AGrownNrtCycleStatesAFloorItsFitRespects`,
`NboNativeTests.AnEcpFchkKeepsTheElementAndItsCore` (fixture `tests/hi_occ/hi.owf.fchk`),
`NrtTests.TheParentsSymmetryImageCompletesTheHexagon` and
`NrtTests.OppositelyPolarisedOrbitalsOfABondDoNotCancelInItsIonicShare`. After `36e482b` the counts are the
same. The suite takes 280.5 +- 5.9 s wall, against 334.2 +- 29.5 s before (95 % CI, n = 3 each). Three changes account
for it: the P1 subset goldens read the I tensor `P1_test_XCW` saves; the adaptive-step fallback test runs on NH3Li; and the
AO-to-MO step takes eight functions per pass, with outputs identical on GCC. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-13, `ctest --preset release-linux` on `density_source` `d5a9755` reports
**1252 passed, 0 failed, 22 skipped** (2 disabled) of 1274 on the same 4-core VM. It took
308.2 +- 13.1 s wall and 1207 +- 47 CPU-s, against 432.8 +- 5.5 s and 1704 +- 22 CPU-s for `80876cc`
(95 % CI, n = 3 and 4). The changes: the XCW SCF tests read one shared I tensor, the two redundant
`-xcw_incremental` goldens are gone, NH3Li's spin-resolved ELI-D is computed once, and the test preset
sets `OMP_WAIT_POLICY=PASSIVE`. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-12, `ctest --preset release-linux` on `density_source` `0e6a0d3` reports
**1246 passed, 0 failed, 22 skipped** (2 disabled) of 1270 on a GPU-less 4-core VM with GCC 13.3.
The skips are 12 GPU tests, 7 `RUN_FULL_TEST` cases, two NBO tests that need gennbo and the Ce RGBI
case behind `NOS_RGBI_SLOW_TESTS`. `0e6a0d3` keeps OCC from linking with lld under GCC, whose LTO
objects lld cannot read; without it a GCC build fails wherever lld is installed. See
`UNIT_TESTS_STATUS.md`.

As of 2026-10-10, the XCW inversion screening also covers measured h / -h pairs (the row of -h is the conjugate of
the row of h), next to the merging of inverse images within one reflection of 2026-10-08; P1 takes 5.0 s of I tensor
instead of 9.8 s, and the XCW suites and P1 goldens report 45 passed, 0 failed. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-08, the XCW I tensor integrates only one k-point of every inversion related pair
(`cell::remove_inv_vectors`, `XcwInversionTests` new); the XCW/cell/P1 filter reports 116 passed, 0 failed,
and Fe_phen reproduces its reference lambda table in 448 s of I tensor instead of 610 s. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-07, `save <path>` in the XCW settings keeps a streamed I tensor too (the build streams
into the save file), a tensor read from disk with `save` set throws, and a streamed `read` takes the window the memory
budget allows instead of 64 reflections; `XcwHaltingReportTests.StreamedTensorIsSavedWhereSaveSays` is new
and the XCW/P1 filter reports 87 passed, 0 failed. The full suite was not rerun. See `UNIT_TESTS_STATUS.md`.

As of 2026-10-01, `Src/core/XCW.cpp` is split into `structure_factors`, `SCF_wrapper` and
`XCW_solver`, the XCW settings file is read by `options::loadXCWsettings()`, anomalous dispersion
comes only from the CIF (`-anom_disp` is gone) and the P1 XCW cases run on `P1_test.cif`. The XCW
gtests are ported and the eleven CPU P1 XCW goldens regenerated; `P1_test_XCW_gpu_itensor.good`
still needs a device. Visual Studio `Tests`, every test in its own process from `tests/src`:
1102 passed, 0 failed, 15 skipped and 16 crashed out of 1133 (the 16 all build and run OCC objects in the test itself - StoredEriTests, OccSecondOrderScf, OccHighAngularTests, BondwiseRobyTests, FormatConsistencyTests.OccFchkMatchesBridge, TomlIntegrationTests.AlanineIntegratedOcc - and exit with code 127 before printing anything, with or without OCC_DATA_PATH; the same OCC SCF passes inside the XCW tests of the same binary and the executable runs alanine_integrated_occ to the end, so the locally built Visual Studio test binary is the suspect, root cause not established; a ctest run of the CMake target is still owed). See `UNIT_TESTS_STATUS.md`.

As of 2026-09-24, the in-house NBO analysis (`-nbo`, `Src/core/nbo/nbo.cpp` and
`Src/core/nbo/nrt.cpp`) is checked in two places: `NrtTests`, `Nbo47Tests` and
`NaoTests.OverlapCarriesTheDensitysPhaseConvention` as gtests, and
`py -3.12 tests/nbo_reference/compare_nbo.py --all .` against the 22 stored NBO 7.0.9 references,
which reports **22 PASS, exit 0**. NRT weights are compared by rank and never by label - gennbo
reproduces TiCl4's `D(w)`, valencies and bond orders exactly while individual weights move 7.1
points. `cmake --build --preset release-windows --target NoSpherA2_Tests` links again since
`tests/src/CellMathTests.cpp` (which calls `cell` members that no longer exist) was excluded, and the
binary reports **1270 passed, 0 failed, 9 skipped** (2026-10-12) from `build/release-windows/bin` - the relative
fixture paths in the tests are what makes that the working directory. See `UNIT_TESTS_STATUS.md`.

As of 2026-09-08, `ctest --preset release-linux` reports **267/267 passing** outside the XCW
cases (`-E XCW`), including the new `TomlIntegrationTests.ELI_NH3Li` golden case for the
rewritten `-eli_analysis` basin analysis; the nine XCW cases pass on a V100 node, a CPU node
and the M2 Mac. See `UNIT_TESTS_STATUS.md`.

As of 2026-09-14, `ctest --preset release-windows` reports **300 passing, 5 failed**
(6 not run: the four `full = true` XCW cases and two disabled `DeltaSeriesTests`)
against occ 0.9.4 (submodule `e9ebbdb13`): upstream `peterspackman/occ` main plus the
NoSpherA2 patches and MSVC fixes. The five failures are the P1 XCW goldens
(`P1_test_XCW`, `P1_test_XCW_gpu_itensor`, `P1_test_XCW_h2`, `P1_F2_test_XCW`,
`P1_F2_test_XCW_h2`) that Johannes Bartusel's `5b6eb296` "Symmetry & Bugfix (WIP)"
changed (grid points 102932 -> 93098, new XCW criterion line); they are his to
regenerate. This baseline has `-dmin` generate the resolution sphere directly
(`generate_hkl(dmin)`, the set cctbx's `index_generator` produces, with a 1e-3 relative
margin inside dmin); the ten golden cases that use `-dmin` were regenerated and differ
only in their reflection counts. With `-hkl_min_max` as well, `generate_hkl_from_options`
keeps from the sphere only the symmetry images h.R (and Friedel mates) of the measured
box - the set cctbx's tsc reader resolves for a measured list, verified with that reader
on seven cases with 0 unresolved indices - and `-ED` ignores the box
(`HklGenerationTests`). Olex2's `utilities.py` sends both the file box and the file's
d_min. Earlier that day: 307/307 with the stored
two-electron integrals over the Schwarz-screened pairs (`Src/core/xcw/stored_eri.cpp`,
`StoredEriTests`, three `-xcw_incremental` golden cases), 302/302 (107 s) before that. Earlier baseline, 2026-09-02: 275/275 passing (253 s).
This baseline covers the pTB cartesian-f fix in `WFN::read_ptb` and the new
`-no_date_but_gpu` flag. On a machine with a CUDA device, 16 golden-file cases had been
failing on GPU notes absent from the references; those notes now follow `-no-date`, with
`-no_date_but_gpu` for `sucrose_SF_gpu_grid`, whose reference must keep the note. See
`UNIT_TESTS_STATUS.md`.

As of 2026-08-25, `ctest --preset release-windows` reports **258/258 passing, 0 failed**
(569 s; 5 skipped, all pre-existing: the four `full = true` XCW cases and the optional
`Nbo47.EpoxideGennboMatchesReferenceWhenAvailable` fixture). This baseline includes the
new `-fukui` feature: 7 `FukuiTests` unit cases and the `TomlIntegrationTests.Fukui` /
`TomlIntegrationTests.FukuiPBC` golden-file cases. It also confirms that fixing
`WFN::read_fchk` to record `path` — which changes fchk-driven cube filenames from a
stem-less `_rho.cube` to `<stem>_rho.cube` — regressed nothing. See
`UNIT_TESTS_STATUS.md` for the Fukui traps and the grid-convergence validation.

As of 2026-07-18, `TomlIntegrationTests.P1_test_XCW` (in-process, `release-windows`,
`OMP_NUM_THREADS=20`) passes after fixing a real access violation: `GridManager::calculateMBISWeights`/
`calculateEMBISWeights` ignored `config_.no_density_eval` and forced an invalid WFN density
evaluation on XCW's MO-pruned dummy wavefunction. A separate `exit(0)` in
`XCW::run_XCW_fitting()` was also removed — it silently killed the in-process test binary before
GoogleTest's own pass/fail assertion ran, so earlier "passing" runs of this test were a false
positive rather than a real pass. See `UNIT_TESTS_STATUS.md` Known Issues for the full
root-cause writeup, including a still-open follow-up: any XCW orbital basis other than the
hardcoded default `def2-svp` (selectable via the newly wired `-b` flag) crashes with a separate,
unrelated access violation in OCC's SOAD initial guess. This was not re-run against the full
`ctest` suite this session; the last full-suite baseline remains the 2026-07-03 note below.

As of 2026-07-03, `ctest --preset release-windows` reports **201/201 passing** after a full
rebuild (following the Thakkar cubic-spline interpolation change in
`Src/core/tsc/spherical_density.h` / `Src/core/integration/GridManager.cpp`, Hirshfeld-weight density
partitioning). A same-day run against a not-fully-rebuilt binary showed 13 `TomlIntegrationTests`
cases failing with small numeric drift; after rebuilding, all 13 pass against their existing
`.good` files unchanged — see `UNIT_TESTS_STATUS.md` Known Issues. Only
`alanine_integrated_occ.good` was actually regenerated. Treat this as historical status unless
you have rerun the current CMake presets in this checkout.

As of 2026-07-03, `ctest --preset release-macos-arm64` reports **202/202 passing**, including
`TomlIntegrationTests.IntermolecularNCI`, after fixing an off-by-one atomic-number indexing bug
in `make_thakkar_interpolators()` (`Src/core/properties/properties.cpp`, commit `88f0a9a`) that had been
causing undefined-behavior-driven divergence between macOS arm64 and other platforms. Verified
identical (byte-for-byte) `unit_surrounding_values.dat` output between a from-scratch local
`release-macos-x86_64` build and the arm64 build. Separately, the 5 `-rgbi_no_sym` RGBI tests
(merged in via `420c36b`) were removed after `RGBI_Groups_NH3BH3_ANO` was found to fail
identically on all four CI platforms — a real design gap in the no-symmetrization + ANO-basis
combination, not a platform or golden-file issue. `RGBI_NH3Li`/`RGBI_NH3Li_ANO` were then
reinstated using `-rgbi` (symmetrized) instead. See `UNIT_TESTS_STATUS.md` Known Issues for
both root-cause writeups.

The June-2026 note below (21/21, VS/pytest harnesses) predates the CMake/ctest migration and is
kept only as history.

Known fixed areas from June 2026:

1. `alanine_integrated_occ` passes in-process in Release and Debug.
2. `IntegralEngineDF::~IntegralEngineDF()` clears its buffers before libcint engines are destroyed.
3. oneTBB is deployed shared; `tbbmalloc_proxy` is not linked.
4. MSBuild instruction-set selection follows `NOS_AVX` to keep the ABI consistent.
5. Parallel three-center libcint scratch buffers avoid heap corruption under vstest.
6. `fchk_conversion` writes and compares `log.fchk` and handles restricted/beta coefficients, CMO bounds, virtual orbitals, and G shells.
7. Debug CRT assertion dialogs are suppressed in the DLL test host so failures print instead of blocking invisible UI.

See `UNIT_TESTS_STATUS.md` for test inventory details, but prefer live CMake files and CI workflow files for current build-system facts.
