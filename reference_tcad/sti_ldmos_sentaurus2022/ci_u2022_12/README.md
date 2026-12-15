# STI LDMOS off-state BV inputs

The archive `sti-ldmos-bv-v1.tar.gz` contains 14 files under `inputs/`.
The [CMake initializer](EnableStiFixtures.cmake) verifies the archive SHA-256
before extraction. It sets `VELA_ENABLE_STI_LDMOS_BV_CI=ON` and replaces the
cached input path with `<build>/sti-ldmos-fixture-v1/inputs`. Rerun the
configure command with `-C` to refresh the extracted inputs after an update.

## Run from the repository root

Use a Release build with HDF5 TDR import and extended80 support. On Windows
use the MSYS2 UCRT64 environment described in the [build guide](../../../README.md#build).

```powershell
cmake --preset windows-ucrt64-release -C reference_tcad/sti_ldmos_sentaurus2022/ci_u2022_12/EnableStiFixtures.cmake
cmake --build --preset windows-ucrt64-release --target sd-sim
ctest --preset windows-ucrt64-release -R '^sti_ldmos_bv_(input|reference)$' --no-tests=error --output-on-failure
ctest --preset windows-ucrt64-release -R '^sti_ldmos_bv_full$' --no-tests=error --output-on-failure
```

The first CTest command checks both inputs without sweeping. Selecting
`full` automatically runs `input` and the 2 V `short` sweep first.
See the [regression guide](../../../tests/regression/README.md#sti-ldmos-off-state-bv)
for the breakdown criterion and the command to run all four tests together.

## Input groups

| Cases | CMD, parameters and grid | Additional inputs |
| --- | --- | --- |
| `input`, `short`, `full` | `pp2574_des.cmd`, `pp2574_des.par`, `n2273_fps.tdr` | `pp2574_des.vela.json`, `ialmob_transport.json`, `ialmob_clipped_candidate.json`, `transport_couples.csv`, `metal.json` |
| `reference` | `STI_LDMOS_reference_150V.cmd`, `u2022_12_silicon_selection.diagnostic.par`, `STI_LDMOS.tdr` | `sti_150v_extended.vela.json`, `metals.json`, `datexcodes.txt` |

Keep the two TDRs and metal descriptions separate. The pp2574 sidecar binds
the grid and PAR by SHA-256. The six-terminal check uses ideal metal and
inserts the parameter declaration into a private CMD copy. The
[runner](../../../tests/regression/sti_ldmos_bv.py) records each case's
input hashes in `<build>/sti_ldmos_bv/<case>-*/inputs.json`.
