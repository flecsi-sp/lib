# AGENTS.md

Guidance for coding agents working in this repository.

## Project Overview

This repository contains the FleCSI-SP utilities library. It is a C++20,
CMake-based, mostly header-only library that provides support code for FleCSI
specializations:

- `flsp/io`: mesh definition interfaces and readers for simple text meshes,
  X3D, ExodusII, and VTK/VTU data.
- `flsp/clr`: mesh coloring, partitioning, and distributed connectivity
  helpers built around FleCSI, MPI, ParMETIS, and optionally Zoltan.
- `flsp/util`: small utility wrappers and aliases over FleCSI utilities.
- `data/mesh`: test mesh fixtures used by unit tests.
- `doc`: Doxygen and Sphinx documentation sources.
- `cmake`: package discovery modules and exported FleCSI-SP CMake package
  templates.
- `spack_repo`: a Spack package recipe for the library.

The installed CMake target is `FleCSI-SP::FleCSI-SP`, backed by the
`FleCSI-SP` `INTERFACE` library target. Public headers are registered through
the `flsp_headers(...)` helper in `flsp/CMakeLists.txt`.

## Dependencies

Core dependencies:

- CMake 3.23 or newer.
- C++20 compiler.
- FleCSI 2.
- MPI through FleCSI.
- ParMETIS, required by the top-level CMake configuration.

Optional dependencies:

- VTK and pugixml when `ENABLE_VTK=ON`.
- ExodusII when `ENABLE_EXODUSII=ON`.
- Zoltan when `ENABLE_ZOLTAN=ON`.
- Doxygen, Sphinx, `sphinx_rtd_theme`, and `sphinxcontrib-tikz` when
  `ENABLE_DOCUMENTATION=ON`.
- clang-format 18 when `ENABLE_FORMAT=ON`.

The Spack recipe in `spack_repo/flecsi_sp/packages/flecsi_sp/package.py`
documents the expected package-level variants and dependency names.

## Build and Test

Prefer out-of-source builds. A typical configure command is:

```sh
cmake -S . -B build -DENABLE_UNIT_TESTS=ON
```

Common CMake options:

- `ENABLE_LIBRARY=ON`: build/export the library target.
- `ENABLE_UNIT_TESTS=OFF`: enable FleCSI unit tests when set to `ON`.
- `ENABLE_X3D=ON`: enable X3D support.
- `ENABLE_VTK=ON`: enable VTK support.
- `ENABLE_EXODUSII=ON`: enable ExodusII support.
- `ENABLE_ZOLTAN=OFF`: enable Zoltan partitioning support.
- `ENABLE_WARNINGS=ON`: add warning flags to the interface target.
- `WARNINGS_FATAL=OFF`: promote warnings to errors.
- `ENABLE_FORMAT=OFF`: add the clang-format target.
- `ENABLE_DOCUMENTATION=OFF`: add Doxygen/Sphinx documentation targets.

Build from the configured build directory:

```sh
cmake --build build
```

Discover tests:

```sh
ctest --test-dir build -N
```

Run all configured tests:

```sh
ctest --test-dir build --output-on-failure
```

In the current local build tree, CTest discovers these tests:

- `mesh`
- `vtk_1`
- `vtk_2`

Those tests are only present when the build was configured with unit testing
and the required optional IO dependencies.

## Coding Conventions

- Keep changes tightly scoped. This is a small header-oriented library, so
  edits to public headers can affect downstream users directly.
- Use the existing namespace layout: `flsp`, `flsp::io`, `flsp::clr`, and
  `flsp::util`.
- Register new public headers with `flsp_headers(...)` in the nearest module
  `CMakeLists.txt`.
- Prefer existing FleCSI utility types and helpers over introducing parallel
  abstractions. Common aliases live in `flsp/util/common.hh`.
- Preserve the existing include guard style: `FLSP_*_HH`.
- Follow the repository `.clang-format`. If formatting support is configured,
  use the CMake format target rather than hand-formatting large changes.
- Keep code ASCII unless an edited file already requires otherwise.
- Add tests under the relevant module, for example `flsp/io/test` or
  `flsp/clr/test`, and wire them through `flsp_add_unit(...)`.

## Important Implementation Notes

- `flsp/io/base.hh` defines the abstract mesh definition API. Readers return
  cell-to-vertex connectivity, optional face data, optional material IDs,
  vertex coordinates, and optional boundary IDs.
- Non-root MPI ranks commonly use `undefined_definition`; reader handlers
  construct concrete definitions on rank 0 and undefined definitions elsewhere.
- `flsp/io/models.hh` contains element shape metadata and helpers for deriving
  lower-dimensional entities such as edges, faces, sides, corners, and
  interfaces.
- `flsp/clr/interface.hh` builds distributed connectivity and FleCSI
  unstructured mesh coloring data.
- `flsp/clr/partition.hh` wraps ParMETIS partitioning and optionally Zoltan.
- Orientation information may be stored using ones' complement ids. Use
  `flsp::util::get_id`, `flsp::util::sign_bit`, and
  `flsp::util::get_sign_id` instead of manually decoding ids.

## CI and Repository State

CI is GitLab-based. `.gitlab-ci.yml` includes `.gitlab/common.yml` and runs:

- clang-format precheck.
- warning check, currently allowed to fail.
- MPI build/test on the Darwin cluster using `mpi/openmpi-gnu`.
- Legion build/test on the Darwin cluster using `legion/openmpi-gnu`.

Before editing, check `git status --short`. This repository may contain local
user changes; do not revert unrelated modifications. Treat the status output
from the current session as authoritative rather than relying on a hard-coded
list of pre-existing changes in this file.

## Documentation

Documentation sources live under `doc/`.

Configure documentation with:

```sh
cmake -S . -B build -DENABLE_DOCUMENTATION=ON
```

Then build the documentation target from the configured build tree. The Sphinx
output is expected under `build/doc`.
