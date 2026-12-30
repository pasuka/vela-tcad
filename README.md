# Vela TCAD

Vela TCAD is a lightweight C++20 prototype for 2-D semiconductor device
simulation. It implements finite-volume Poisson and drift-diffusion solvers,
engineering device sweeps, post-processing diagnostics, and optional pybind11
Python bindings plus optional HDF5-based import tooling.

The project is intentionally transparent and small. It is useful for solver
development, regression experiments, and device-trend smoke tests. It is not a
calibrated commercial TCAD replacement.

For the qualified SDevice cmd frontend packages, installation commands and exact case
support levels, see the [SDevice delivery guide](docs/sdevice_delivery.md).
Current source builds provide `sd-sim [options] deck.cmd` as the preferred entry;
`vela device [options] deck.cmd` remains available. See the
[CLI support and reserved options](docs/sentaurus_sdevice_workflow.md#21-调用形式).
Previously qualified packages retain their recorded entry points and capabilities.

## SDS Desktop Quick Start

Semiconductor Device Simulator (SDS) is the Windows desktop app for running
built-in `sd-sim` cases. Extract the full Windows ZIP and open `SDS.exe`.
The tutorial runs PN2D Zero Bias and uses bundled results to show curves, meshes,
fields and snapshots. It also shows where to find the solver log and Sentaurus input.

![SDS English quick-start tutorial recorded on a ThinkPad T470p](docs/media/sds-getting-started-en.gif)

[SDS user guide and Windows packaging](docs/vela_workbench.md)

## What Is Implemented

Core solver capabilities:

- 2-D triangular device meshes with regions, contacts, edge topology, and box
  geometry.
- Material database for Si and SiO2, with optional JSON material overrides.
- Region doping, fixed charge, interface sheet/fixed/trap charge, and explicit
  Poisson boundary segments.
- Poisson assembly and solve, including a scaled assembly path for
  `scaling.mode = "unit_scaling"`.
- Drift-diffusion assembly with Scharfetter-Gummel fluxes.
- Gummel and coupled Newton nonlinear solves.
- Adaptive DC sweeps for IV, quasi-static CV, and reverse-bias/BV diagnostics.
- Contact-current, terminal-charge, stored-charge, and electric-field
  diagnostics.
- Mobility, recombination, impact-ionization, and Slotboom bandgap-narrowing
  model hooks used by the validated reference cases and focused tests.
- CSV and VTK outputs for regression and visualization.
- Optional Python API for the implemented C++ paths.
- Optional HDF5 inventory and neutral export tooling.

Current device-level validation coverage is maintained under `reference_tcad/`.
It includes Sentaurus-backed PN, NMOS, Schottky, breakdown-method,
TransportModels, and Genius NPN BJT fixtures with explicit acceptance
boundaries.

Input unit modes:

- No `scaling` field keeps the legacy SI behavior used by older decks.
- `"scaling": {"mode": "unit_scaling"}` enables common external TCAD input
  units at the schema boundary.

Implementation boundaries:

- BV output is a diagnostic sweep with maximum edge-field and convergence
  indicators, not a calibrated avalanche breakdown prediction.
- Quasi-static CV is finite-difference terminal-charge extraction, not an AC
  small-signal matrix solve.
- Schottky DC sweeps support the `dirichlet_barrier` prototype with Gummel and
  voltage-driven `thermionic_robin` contacts with coupled Newton. The
  thermionic model requires positive electron and hole emission velocities.
  See the [contact configuration](docs/config_schema.md#contacts).

Current PN2D BV template policy:

- Template version 3 defaults to the qualified atomic
  `element_edge_sg_gss_laux` profile: element-edge SG/GSS-Laux current,
  element-vertex box source mapping, Bernoulli midpoint density,
  mixed-Voronoi node volumes, and non-obtuse mesh enforcement.
- `legacy_cell_reconstructed` is the complete rollback profile and restores
  the former cell-reconstructed/barycentric configuration.
- This qualification is limited to the validated non-obtuse PN2D BV M0/M2
  Tri3 mesh family. Global C++ defaults and the PN2D IV template are unchanged.

## Documentation Map

Start here:

- [docs/README.md](docs/README.md): documentation index and reading paths.
- [SDevice workflow](docs/sentaurus_sdevice_workflow.md): run a prepared CMD
  with `sd-sim` and interpret its outputs.
- [docs/architecture.md](docs/architecture.md): implementation and module map.
- [docs/config_schema.md](docs/config_schema.md): JSON configuration reference.
- [docs/validation/pn2d_bv_validation.md](docs/validation/pn2d_bv_validation.md):
  current PN2D BV validation decision, scope, and evidence map.
- [tests/regression/README.md](tests/regression/README.md): regression runner
  behavior and assertion fields.
- [reference_tcad/README.md](reference_tcad/README.md): neutral reference CSV
  fixture workflow.

Dated validation reports preserve point-in-time evidence. They are not the
source of truth for current defaults when a later decision document supersedes
them.

## Build

For cloud builds controlled from local PowerShell or Codex, see the
[Codespaces setup](docs/codespaces.md). No VS Code extension is required.

On Windows, this repository is developed primarily in MSYS2 UCRT64. If a tool or agent needs to build, test, or debug on Windows, it should assume `D:\msys64\ucrt64` is the default toolchain unless the user says otherwise.

Prerequisites:

- CMake 3.21 or newer
- C++20 compiler
- System Boost 1.84 or newer, including Multiprecision and PFR headers.
  PFR field-name reflection is required; CMake does not download a separate PFR.
  Vela uses `Boost::headers` and checks the reflection API during configuration;
  an independent `boost_pfrConfig.cmake` is not required.
- Eigen 5.0.1 or newer within the 5.x series (the CMake package/target names
  remain `Eigen3` / `Eigen3::Eigen`). CMake uses a compatible installed package
  or downloads the official 5.0.1 headers with a pinned SHA-256. An older
  distribution `libeigen3-dev` package is not used for Vela compilation.
  For offline builds without a compatible installed package, provide extracted
  Eigen 5.0.1 sources with `-DFETCHCONTENT_SOURCE_DIR_VELA_EIGEN=/path/to/eigen-5.0.1`.
- nlohmann/json
- Catch2 v3
- Python 3 interpreter for CTest regression orchestration
- HDF5 development package and HighFive 3 for restart storage. CMake uses an
  installed HighFive package or fetches the pinned v3.3.0 source. TDR import is
  separately controlled by `VELA_ENABLE_HDF5`; disabling import does not disable
  the required state archive library.
- Python `numpy` and `h5py` for state preparation and regression tests. Use the
  same Python interpreter selected by CMake; its h5py build and loaded HDF5
  runtime must be compatible.
- Python `jsonschema` for full Sentaurus IR schema validation in regression tests.

Ubuntu/Debian:

```bash
sudo apt-get update
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y \
  build-essential \
  cmake \
  ninja-build \
  libboost-dev \
  libeigen3-dev \
  nlohmann-json3-dev \
  libspdlog-dev \
  catch2 \
  python3 python3-numpy python3-h5py python3-jsonschema \
  libhdf5-dev libzstd-dev
```

Use these installation steps for initial setup or confirmed missing dependencies.
Verify that the distribution provides Catch2 v3; CMake requires version 3.
The Python interpreter is required even when the optional Python API is disabled.
If running as root without `sudo`, omit `sudo` from these commands.

Configure and build:

```bash
cmake --preset windows-ucrt64-debug
cmake --build --preset windows-ucrt64-debug
```

These presets require Ninja. For a Linux build without the Windows presets,
see the out-of-tree build commands in [AGENTS.md](AGENTS.md#environment-and-build).

The repository also ships `CMakePresets.json`, so CMake Tools and command-line
workflows can share the same Windows UCRT64 configuration.

Preset summary (from `CMakePresets.json`):

| Preset | Kind | Binary dir | Python | TDR import | Typical command |
| --- | --- | --- | --- | --- | --- |
| `windows-ucrt64-debug` | Configure / Build / Test | `build/` | OFF | ON | `cmake --preset windows-ucrt64-debug` |
| `windows-ucrt64-debug-python` | Configure / Build / Test | `build-python/` | ON | ON (inherited) | `cmake --preset windows-ucrt64-debug-python` |
| `windows-ucrt64-poisson` | Test | `build/` | OFF | ON | `ctest --preset windows-ucrt64-poisson` |

HDF5 and HighFive are required for production restart storage in every preset;
configuration fails if the state-storage dependencies are unavailable. The
optional TDR import tools can be disabled with `VELA_ENABLE_HDF5=OFF` without
disabling HDF5 state storage.

The oneMKL PARDISO backend is compiled by default on Windows and Linux.
Override this with `-DVELA_ENABLE_MKL_PARDISO=OFF`. An existing CMake cache
retains its previous setting. Compilation needs no MKL SDK. Explicit
runtime selection with `VELA_LINEAR_SOLVER=pardiso_mkl` requires the installed
runtime path and its dependent-library search path, as described in
[the configuration reference](docs/config_schema.md).

### Windows / MSYS2 UCRT64

The Windows development environment uses MSYS2 UCRT64, typically at
`D:\msys64`. The Windows presets prepend the required UCRT64 directories to
their configure, build, and test environments, so they also work from a plain
PowerShell session:

```powershell
D:\msys64\ucrt64\bin\cmake.exe --preset windows-ucrt64-debug
D:\msys64\ucrt64\bin\cmake.exe --build --preset windows-ucrt64-debug
```

Configured MinGW build trees also use the repository compiler and linker
launcher in `scripts/with_ucrt64_path.cmd`. Consequently, a direct command such
as `D:\msys64\ucrt64\bin\cmake.exe --build build` can start `cc1`/`cc1plus`,
`collect2`, and `ld` without manually editing `PATH`. This setting is
repository-local and does not change the Windows system or user environment.
Set the UCRT64 `PATH` manually only when invoking raw MSYS2 tools outside these
CMake workflows.

For direct simulation runs, the same launcher supplies the runtime DLL path:

```powershell
.\scripts\with_ucrt64_path.cmd .\build-release\vela_example_runner.exe --config .\path\to\case.json
```

It also supports frozen runner copies outside `build-release/`. If an installed
DLL such as `libcholmod.dll` is reported missing before any solver output, use
the launcher with the matching UCRT64 installation to supply its search path. Build
performance runs with the `windows-ucrt64-release` configure and build preset.

For initial setup or environment repair, install packages from a UCRT64 shell.
`pacman -Syu` is a system update step, not a prerequisite for each repository task:

```bash
pacman -Syu
pacman -S --needed \
  mingw-w64-ucrt-x86_64-toolchain \
  mingw-w64-ucrt-x86_64-cmake \
  mingw-w64-ucrt-x86_64-ninja \
  mingw-w64-ucrt-x86_64-boost \
  mingw-w64-ucrt-x86_64-eigen3 \
  mingw-w64-ucrt-x86_64-nlohmann-json \
  mingw-w64-ucrt-x86_64-spdlog \
  mingw-w64-ucrt-x86_64-hdf5 \
  mingw-w64-ucrt-x86_64-zstd \
  mingw-w64-ucrt-x86_64-catch \
  mingw-w64-ucrt-x86_64-python \
  mingw-w64-ucrt-x86_64-python-numpy \
  mingw-w64-ucrt-x86_64-python-h5py \
  mingw-w64-ucrt-x86_64-python-jsonschema \
  mingw-w64-ucrt-x86_64-gdb
```

Use `python` instead of `python3` if the UCRT64 shell does not provide a
`python3` alias.

## Test

Run the full suite:

```bash
ctest --preset windows-ucrt64-debug --parallel 2 --no-tests=error
```

Use the matching preset for other build configurations. On CTest 3.29 and later,
a test preset with `execution.jobs: 0` permits unbounded test parallelism
outside job-server integration. An explicit `--parallel 2` is a conservative
cap on simultaneous tests, not on threads inside each solver.

Useful focused groups (use the build directory for the selected configuration).
Use `-N` to verify the intended selection, including all three smoke-test names:

```bash
ctest --preset windows-ucrt64-poisson --parallel 2 --no-tests=error
# DD and DC sweep tagged wrappers plus the Newton trend guard:
ctest --test-dir build --output-on-failure --no-tests=error -R "^(dd|newton_trend_stop|dc_sweep)$"
ctest --test-dir build --output-on-failure --no-tests=error -R "^reference_tcad_regression$"
ctest --test-dir build --output-on-failure --no-tests=error -R "^sentaurus_import_tools$"
```

For the optional Ogawa TDR import and round-trip checks, first list the
selected tests and verify all three names appear before running them:

```bash
ctest --test-dir build -N -R "^(sdevice_ogawa_tdr|sdevice_tdr_format_solves|sdevice_dfise_tdr_roundtrip)$"
ctest --test-dir build --output-on-failure --no-tests=error -R "^(sdevice_ogawa_tdr|sdevice_tdr_format_solves|sdevice_dfise_tdr_roundtrip)$"
```

These three checks require the configured Ogawa TDR capability (HDF5 and
Zstandard development libraries). A partial or empty selection is not
evidence that all three tests ran.

Named CTest targets exposed by `CMakeLists.txt`:

| Target | Always present | Notes |
| --- | --- | --- |
| `poisson` | Yes | Poisson-focused Catch2 entry |
| `dd` | Yes | DD/Gummel-focused Catch2 entry |
| `device_stability` | Yes | Device stability checks |
| `dc_sweep` | Yes | DC sweep behavior |
| `electric_field_diagnostics` | Yes | Electric-field diagnostics |
| `boundary` | Yes | Boundary-condition checks |
| `schottky` | Yes | Schottky contact prototype checks |
| `interface` | Yes | Interface charge checks |
| `reference_tcad_regression` | Yes | Reference TCAD conversion/comparison tools |
| `sentaurus_import_tools` | Yes | Python-level import-tool checks |
| `python_api` | Conditional | Present when `VELA_ENABLE_PYTHON=ON` |
| `sdevice_ogawa_tdr` | Conditional | Present when `VELA_HAS_OGAWA_TDR` is enabled |
| `sdevice_tdr_format_solves` | Conditional | Present when `VELA_HAS_OGAWA_TDR` is enabled |
| `sdevice_dfise_tdr_roundtrip` | Conditional | Present when `VELA_HAS_OGAWA_TDR` is enabled |

The `reference_tcad_regression` target verifies the neutral CSV conversion and
comparison tools used by checked-in cross-TCAD fixtures.

For HDF5 import workflows and tool usage, see the documentation index and the
reference fixture workflow docs under `docs/` and `reference_tcad/`.

## Run Reference Cases

Validated device inputs, comparison reports, and reproduction entry points are
listed in [reference_tcad/README.md](reference_tcad/README.md).  Each fixture
documents the required run order because multi-stage continuation cases cannot
in general be launched from a single standalone deck.

The [regression guide](tests/regression/README.md) lists CMake options for
source-level tests. The [SDS catalog](docs/vela_workbench.md#packaged-cases-and-ctest)
lists the cases included in the desktop package.

## Optional Python API

The Python extension is disabled by default. To enable it, install Python
development headers and pybind11, then configure with `VELA_ENABLE_PYTHON=ON`:

```bash
# Ubuntu/Debian
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y python3-dev pybind11-dev

cmake --preset windows-ucrt64-debug-python
cmake --build --preset windows-ucrt64-debug-python
ctest --preset windows-ucrt64-debug-python -R python_api
```

The `windows-ucrt64-debug-python` preset still honors `VELA_ENABLE_HDF5=ON`
from the base preset, so the optional import tooling remains available when
HDF5 is installed.

On Windows/MSYS2:

```bash
pacman -S --needed mingw-w64-ucrt-x86_64-pybind11
```

The generated package is placed under `build-python/python/<config>/vela`, for example
`build-python/python/Debug/vela`. The CTest `python_api` target sets `PYTHONPATH`
automatically.

The Python API is intentionally thin and only documents behavior exercised by
the C++ core and tests.

## Debug

Use a Debug build and the debugger from the same toolchain as the build.

Windows/MSYS2 UCRT64:

```bash
gdb --args build/test_poisson.exe
```

For VS Code or another MI-compatible debugger, point `miDebuggerPath` to:

```text
D:\msys64\ucrt64\bin\gdb.exe
```

Avoid mixing MSYS2 UCRT64, CLANG64/MINGW64, and Visual Studio build outputs in
the same build directory.
