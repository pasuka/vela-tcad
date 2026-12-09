# TrenchGateIGBT 2D DF-ISE regression

The fixture uses the 8,287-node grid from the V-2024.03 TrenchGateIGBT 2D
comparison. It contains two standalone preprocessed CMDs, one explicit
parameter file, and a shared GRD/DAT export. Each test stages just the selected
CMD and the three common files, then runs `sd-sim` with binary64 UMFPACK.

- `iv_des.cmd` runs the isothermal transfer and output curves through all
  nine stages. The checks cover the exact 41 and 81 requested sampling
  biases and collector current at the two final biases.
- `bv_des.cmd` runs the isothermal off-state sweep with the collector series
  resistor. Its unit-depth current stop is 1 nA/µm. The check requires the
  first accepted threshold crossing and compares the internal collector
  voltage with the 546.277145 V V-2024.03 reference.

Set `VELA_ENABLE_TRENCHGATE_IGBT_IV_CI=ON` to register IV alone, or
`VELA_ENABLE_TRENCHGATE_IGBT_CI=ON` to register both tests. Both options default
to `OFF` in local CMake configurations. The regular GitHub CI workflow enables
the IV option. This fixture requires
`VELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12` and UMFPACK.
Run the group with `ctest --test-dir <build> -L '^trenchgate-igbt$' --output-on-failure`.
The run directories and logs are under `<build>/trenchgate-igbt-reports/`.
