# Extended80 SLOT BVDS performance candidate

Enable the optional candidate with `-DVELA_ENABLE_SLOT_BVDS_P0=ON` when configuring
the extended80 runner. The default is OFF. The candidate applies to the
`slot_population_bvds_v1` external-resistor Newton sweep. It does not change
the precision, stopping criteria, circuit model, ordering or correction budget.
With a candidate build, set `VELA_SLOT_BVDS_P0=0` for a stock control in the
same executable. Leave the variable unset (or set it to 1) for the candidate.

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
