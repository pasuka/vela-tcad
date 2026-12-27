# Extended80 SLOT BVDS performance candidate

Enable the optional candidate with `-DVELA_ENABLE_SLOT_BVDS_P0=ON` when configuring
the extended80 runner. The default is OFF. The candidate applies to the
`slot_population_bvds_v1` external-resistor Newton sweep. It does not change
the precision, stopping criteria, circuit model, ordering or correction budget.
To disable the SLOT candidate at runtime, set `VELA_SLOT_BVDS_P0=0`.
Leave the variable unset (or set it to 1) for the candidate. The generic
linear controls below remain independent of this runtime switch.

- IALMob uses buffered cell and edge evaluation with ordered reduction.
  Automatic selection takes at most four physical cores. Explicit
  `VELA_JACOBIAN_ASSEMBLY_THREADS` values follow the existing power-of-two
  budget. `VELA_EXTENDED_IAL_ASSEMBLY=serial` still forces serial evaluation.
- On a GNU-compatible x86-64 build with 16-byte extended80 slots,
  CMake checks the two Eigen 5.0.1 header digests and prepares a build-local
  include tree. Two 2-by-2 tiles preserve the original depth order and
  memcpy packs pairs of rows. Other layouts use Eigen's stock kernels.
  A status message reports the build choice. The runner reports actual
  `assembly_threads`, `x87_tiles` and `memcpy_packs` under `slot_bvds_p0`.
- The converged frame supplies split terminal currents for publication.
  Frames needing extra fields or a metal pad reaction retain reassembly.
- Independent constraint restoration may reuse the full-system EFT defect
  only when every restored component is unchanged, including signed zero.
  Coupled corrections still require a fresh audit.

Run `test_extended80_local_contract` and compare both settings against the same
archived cold state. Check accepted and rejected trials, CSV, archive state
words, threshold crossing and linear errors. With `VELA_PROFILE_EXTENDED_SLOT=1`,
compare continuity assemblies, EFT calls and numerical factorizations separately.
Do not attribute shared-host timing variation to one optimization.

## Extended80 linear optimizations across device profiles

New CMake builds default to `VELA_ENABLE_EXTENDED80_LINEAR=ON` for published
extended80 stages, including cold start, fixed bias and external circuits.
Existing build directories keep their cached choice. Pass
`-DVELA_ENABLE_EXTENDED80_LINEAR=ON` to update a cached OFF value.
The option leaves binary64, parallel assembly, terminal current reuse,
linear solver selection and the defect method unchanged.
For an isolated linear comparison leave `VELA_ENABLE_SLOT_BVDS_P0=OFF`.
When both build options are ON, the generic linear controls take precedence
for the two linear features. The SLOT flag still selects the other SLOT
optimizations. With the generic option OFF the previous SLOT switch applies.

Each runtime control defaults to 1 in the generic build. Use 0 to disable.
Other values are rejected. For a stock control build, set both CMake options
`VELA_ENABLE_EXTENDED80_LINEAR` and `VELA_ENABLE_SLOT_BVDS_P0` to OFF.

| Environment variable | Applies to |
| --- | --- |
| `VELA_EXTENDED80_PANELS` | x87 scheduling and memcpy left packing during ExtendedSparseLu compute and factorize |
| `VELA_EXTENDED80_EFT_REUSE` | Duplicate EFT audit after unchanged independent constraint restoration |

The Eigen layout and platform checks above still apply. Unsupported panels
use stock Eigen without disabling EFT reuse. The extended runner reports
`extended80_linear` in its stage JSON. Check actual `x87_tiles` and
`memcpy_packs` rather than relying on `panels_requested`. The counters
`eft_evaluations` and `eft_reuses` count full and skipped bordered-system
EFT evaluations. No defect is cached across solves or Newton updates.
A changed direction, including a signed zero change, forces reevaluation.
Coupled restoration and refinement always reevaluate. MP100 is unaffected.

Run `test_extended80_local_contract "[extended_linear]"`. Compare the four
combinations of the controls in the same executable with identical inputs
and thread settings. For the finite-metal STI fixture run
`ctest --test-dir <build> -R "^sti_ldmos_bv_short$" --no-tests=error --output-on-failure`
with both controls set to 0 and again to 1. Compare the accepted CSV, attempt
history, and HDF5 state words. See the [fixture setup](../tests/regression/README.md#sti-ldmos-off-state-bv).
