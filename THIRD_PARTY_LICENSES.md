# Third-party licences

NoSpherA2 itself is released under the BSD 2-Clause licence (see [LICENSE](./LICENSE)).
This file lists what it builds against or ships, with the licence and the upstream
location. Versions and licence texts were checked against the CMake files and the
fetched sources (`LICENSE` / `COPYING` files); the full texts are in those files.

Binary distributions must keep the copyright notices below (MIT, BSD) and, for MPL-2.0
code, make the source of that code available; see the libxc entry.

## Fetched at build time

| Component | Version | Licence | Upstream |
|---|---|---|---|
| libxc | 6.2.2 | MPL-2.0 | https://libxc.gitlab.io, https://gitlab.com/libxc/libxc |
| nlohmann/json | 3.11.3 | MIT | https://github.com/nlohmann/json |
| metatensor-core (via featomic) | 0.1.20 | BSD-3-Clause | https://github.com/metatensor/metatensor |
| GoogleTest (tests only, not shipped) | commit 03597a01 | BSD-3-Clause | https://github.com/google/googletest |

**libxc** is used unmodified. It is downloaded from the upstream release archive
(`https://gitlab.com/libxc/libxc/-/archive/6.2.2/libxc-6.2.2.tar.gz`) and linked
statically. Its complete source is available from that URL; the licence text is the
`COPYING` file of that archive (Mozilla Public License 2.0, https://www.mozilla.org/MPL/2.0/).

**nlohmann/json**: Copyright (c) 2013-2022 Niels Lohmann. MIT licence; the permission
notice is the `LICENSE.MIT` file of the upstream release.

**metatensor**: Copyright (c) 2023, metatensor developers. BSD-3-Clause.

**GoogleTest**: Copyright 2008, Google Inc. BSD-3-Clause.

## Git submodules

| Component | Licence | Upstream |
|---|---|---|
| mdspan (Kokkos) | Apache-2.0 with LLVM exception | https://github.com/kokkos/mdspan |
| featomic | BSD-3-Clause (Copyright (c) 2023, featomic developers) | https://github.com/metatensor/featomic |
| DUSK | BSD-2-Clause (`dusk/LICENSE`) | https://github.com/RealUranar/DUSK |
| DUSK's D4 and D3 parameter tables (compiled into DUSK; used by `-dusk` and `-interaction_energy`) | Apache-2.0, from tad-dftd4, tad-dftd3 and tad-mctc (Grimme group); licence and origin in `dusk/data/d4/` and `dusk/data/d3/` (`LICENSE`, `README.md`) | https://github.com/dftd4/tad-dftd4, https://github.com/dftd3/tad-dftd3, https://github.com/tad-mctc/tad-mctc |
| DUSK's EEQ parameters (compiled into DUSK; charges of D4 and of the SALTED fill) | Apache-2.0, from multicharge and mctc-lib (Grimme group); licence and origin in `dusk/data/eeq/` (`LICENSE`, `README.md`) | https://github.com/grimme-lab/multicharge, https://github.com/grimme-lab/mctc-lib |
| BITE (in DUSK, `dusk/extern/bite-src`) | BSD-2-Clause (its `LICENSE`) | https://github.com/RealUranar/BITE |
| BasisSetGenerator | licence pending (no licence file in the repository) | https://github.com/AK-Kleemiss/BasisSetGenerator |

mdspan's `LICENSE` is the Kokkos one: Apache License 2.0 with LLVM exceptions.
BITE and DUSK each vendor doctest (MIT, tests only) under their `third_party/` folder.

## Programs in the Olex2 zips

| Component | Licence | Upstream |
|---|---|---|
| pTB (`ptb`, from https://github.com/AK-Kleemiss/ptb) | no licence file upstream; changed and shipped with the permission of its authors, given to Florian Kleemiß | https://github.com/grimme-lab/ptb |

## System and optional libraries (not redistributed by the source tree)

| Component | Licence | Notes |
|---|---|---|
| Intel oneMKL | Intel Simplified Software License | BLAS/LAPACK on x86-64 Linux/Windows; taken from the build environment, linked statically |
| OpenBLAS | BSD-3-Clause | BLAS/LAPACK on Windows ARM64 and other builds without MKL; https://github.com/OpenMathLib/OpenBLAS |
| Arm Performance Libraries | Arm licence (accepted at install) | Optional replacement for OpenBLAS on aarch64 |
| Apple Accelerate | Apple SDK licence | BLAS/LAPACK on macOS, system framework |
| CUDA runtime / cuBLAS | NVIDIA CUDA Toolkit licence | Optional (`NOSPHERA2_USE_CUDA`) |
| CUTLASS | BSD-3-Clause (per upstream, https://github.com/NVIDIA/cutlass; not present in this tree, not verified here) | Optional, CUDA builds only (`NOSPHERA2_USE_CUTLASS`), fetched v4.7.1 |
| HIP / ROCm runtime | AMD / MIT-style ROCm licences | Optional (`NOSPHERA2_USE_HIP`) |
