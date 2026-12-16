# SimpleMOS n17 Id–Vg CTest

This case uses the two-dimensional `GettingStarted/swb/SimpleMOS` n17
workbench parameters from Sentaurus V-2024.03. The gate length is 0.25 µm,
the well concentration is 10¹⁷ cm⁻³, the gate-oxidation time is 10, and
the LDD implant dose is 10¹⁴ cm⁻². The reference is a native SDevice
sweep from 0 to 2.5 V at a fixed drain voltage of 0.05 V and 300 K.

- [simplemos_des.cmd](simplemos_des.cmd) and [models.par](models.par)
  contain the simulation stages and material parameters. The gate
  touches only oxide and nitride. `Barrier=0` selects a Vela metal gate
  with the same zero boundary offset.
- The grid archive contains the 1,542-node DF–ISE mesh and active
  doping exported from the process TDR. The DAT retains the nodal net,
  boron, phosphorus and arsenic concentrations in cm⁻³.
- [reference.csv](reference.csv) contains the 51 requested native
  drain currents in A/µm. [numerics.json](numerics.json) selects the
  Vela Unit population and element-box controls.

Configure with `-DVELA_ENABLE_MOS_REFERENCE_CI=ON` and build `sd-sim`
with SuiteSparse UMFPACK and the `sentaurus_u2022_12` physical constants
profile. Run `ctest --test-dir <build> -R '^simplemos_idvg_sdevice$'
--no-tests=error --output-on-failure`. The test checks all 51 biases,
requires a complete sweep, and bounds the maximum current deviation
relative to the full-scale reference current and the endpoint current
relative deviation at 2%. The report lists biases with a current sign
difference, including near-zero leakage. Reports are written under
`<build>/mos-sdevice-reports`.
