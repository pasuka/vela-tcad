# TrenchGate NMOS local field comparison

The standalone comparator and the optional CTest runner share the local
field limits. Newton convergence and terminal checks remain separate. The [candidate contract](../../configs/trenchgate_nmos_field_candidates.json)
defines absolute and relative limits in the physical units recorded there.
For standalone diagnostics use the double precision baseline. Label any
extended precision reference separately.

## Opt-in self-consistent regression

Use an out-of-tree Release build with NumPy, SuiteSparse UMFPACK, HDF5
state archives, and native extended80 (64 significand bits). The opt-in
switch is off by default. Enabling it with no data override restores the
[five bundled archives](../../reference_tcad/trenchgate_nmos_sentaurus2024/ci_v2024_03/README.md)
into the build directory. Daily runs need no Sentaurus executable or download.

```sh
cmake -S . -B build-tg -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DVELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12 \
  -DVELA_ENABLE_TRENCHGATE_NMOS_CI=ON
cmake --build build-tg --target sd-sim --parallel 4
ctest --test-dir build-tg -L '^trenchgate-nmos$' --no-tests=error --output-on-failure -j4
```

Configuration prints the resolved data directory and checks all four input
manifests, command files, bias sequences, IV lengths and 180 reference point
digests. Set `TG_PACK` to that directory to use the standalone runner below.

### Optional external inputs

For a shared archive with a top-level `data/` directory, stage a fresh
private copy before configuring. Set `TG_PACK` to a new local directory
and obtain the expected SHA-256 from a trusted record.

```sh
python scripts/trenchgate_nmos_inputs.py --archive "$TG_ARCHIVE" \
  --sha256 "$TG_SHA256" --data "$TG_PACK"
```

For an existing qualified directory, skip staging. Pass
`-DVELA_TRENCHGATE_NMOS_DATA="$TG_PACK"` at configure time or set the
environment variable of the same name. The cache path takes precedence.
An invalid override fails configuration. To use the bundled inputs again,
clear both the cache path and the environment variable.

### Running and reviewing results

Expect four tests. Under parallel CTest they share the `vela_heavy_sim`
resource lock with SLOT LDMOS, TrenchGate IGBT and Templates LDMOS D5.
The [runner](../../scripts/run_trenchgate_nmos_ci.py)
launches sd-sim on a fresh copy of the command inputs for each case.
Allow at least 1 GiB of free temporary space per concurrent run. To
preserve the generated decks, solver logs and snapshots for inspection,
run it with `--case bvds --data "$TG_PACK" --launcher build-tg/sd-sim
--report build-tg/audit --keep-run build-tg/bvds-new` in a fresh directory.

Each pack subdirectory contains `command.json` (sd-sim arguments and
SHA-256 digests of flat files in `cmd/`, including CMD, PAR, GRD and DAT),
`reference.json` (ordered biases and SHA-256 digests of one-based
`point-NN.npz` files) and the fixed native arrays. Bind DF-ISE exports to
regional node order after checking coordinates and triangle connectivity.
Store regional IDs as `<region>/ids` and vertex arrays as
`<region>/<field>` in contract units. Preserve the provenance and digest of
the entire pack separately. The runner checks the file digests against the
manifest, which is itself a trusted input.

| Case | Reference points | Main sweep | Backend |
| --- | ---: | --- | --- |
| diode | 51 | 0 to 5 V | double, UMFPACK |
| idvg | 41 | 0 to 8 V at 10 V drain | double, UMFPACK |
| idvd | 41 | 0 to 20 V at 8 V gate | double, UMFPACK |
| bvds | 47 | 2 to 2047.771626145435 V supply after the 1 V stage | extended80, SparseLU |

The first three use `iv.json` with pairs of volts and native current
(A for MOS, A/um for the diode). The MOS width factor is 500000.
For BVDS include the process coordinates, checked schedule, native
`innerDP`, `innerEP`, `inner128` in V and `IdEP` in A/um for each point.
Include `<region>/ep` and `<region>/hi` for total avalanche generation
from the 80-bit and independent 128-bit native sweeps. The BVDS profile
is specific to the 300 K pp59 deck, ideal metal and prescribed checkpoints.
Reaching the first sampled 100 uA crossing does not establish identical
free-running step selection or automatic stopping.

The explicit TrenchGate NMOS DC and BV profiles record positive finite
`RHSMax` and `RHSFactor` operands with W102. They do not apply them as
stopping rules. The general parser still rejects these operands by default.
The separate `--population-rhs-controls` option maps compatible DC controls
as described in the [configuration schema](../config_schema.md).

The dedicated DC profile enables box transport and average-box field
output. The BVDS profile requests all accepted main-sweep snapshots.
Retained ideal-metal triangles contribute only geometry, never additional
electrical unknowns. The runner checks 4017 field groups at 180 biases
across the four cases. All BVDS avalanche nodes must pass against both
higher references, which must also agree. Every double-precision failure
must meet the precision-sensitivity test below. All other field checks
use double precision. Keep the raw double-precision results in
`bvds-precision.csv`. This policy applies only to this qualified pack.

Every reported IV sample must meet an absolute plus relative limit in
A/um. The absolute term is 1e-12 for DC and 1e-17 for BVDS. The relative
term is 1e-5 times the native magnitude. BVDS also requires agreement
within 1e-6 V on inner drain voltage. The current threshold is 2e-10 A/um.
Use the 30 mA crossing for Vth, maximum sampled gradient for gm, the
secant spanning 0.3 V for Ron, and 100 uA/um for the diode Vf diagnostic.
Interpolate terminal crossings only. Report derived errors separately
from the pointwise limits and from local continuity diagnostics.

## Pairing and coverage

Run from the repository root in an environment with NumPy and the repository
Python helpers on the import path.

```sh
python scripts/diagnostics/compare_trenchgate_nmos_fields.py mesh.json point.vtu snap.dat
python tests/regression/test_trenchgate_nmos_fields.py
```

Use `--diode` for the diode. Supply matching DF-ISE .dat and .grd files with
the same stem. Pair by bias using the Vela sweep ledger and the native plot
schedule before invoking the comparator. For the resistor sweep match the
applied supply voltage. Record both inner voltages and terminal currents.
Never interpolate a missing field snapshot. A passing snapshot alone
does not certify a sweep. Record outstanding coverage explicitly.

The comparison covers every vertex of the Si transport regions Silicon_1
and PolySilicon_1 (Silicon_1 alone for the diode), including contacts,
interfaces and low-signal vertices. The vertex numbering within each region
must preserve coordinate order and triangle connectivity. Use the
semiconductor trace at shared dielectric vertices. The native vector form
requires component agreement, using the Euclidean norm of the difference.
A scalar native magnitude supports only a magnitude comparison. Scalar
fields retain their signs. Missing fields, inconsistent shapes and
nonfinite values invalidate a comparison.

## Interpreting the candidate

For each vertex let `s` be the reference magnitude. For densities use
`0.01 * max(s, 1e7 cm^-3)` to retain the 1% criterion above the low-density
floor. Both densities must be positive. For the other fields use
`absolute + relative * s`. Potential limits are in volts and distinguish
the electrostatic and carrier potentials. Fields, mobility and currents
use separate floors, since near equilibrium large relative current errors
can represent small absolute fluxes. Rates use a common floor to keep
near-zero regions in the comparison. The limits are provisional engineering
targets and require independent cross-device qualification.

The peak ratio is the largest absolute difference divided by the applicable
local limit. A ratio greater than one fails the field in that region.
The active count marks vertices where the relative contribution equals or
exceeds the absolute floor. It does not filter any vertex. Percentiles and
relative L2 are descriptive. A zero reference norm has no relative L2.
The command emits JSON and exits with code 1 for any field failure.
An exception invalidates the result. Never infer success from missing JSON.

See the [VTU configuration](../config_schema.md) for `vtk_box_transport`.
Use this switch for the corresponding ordinary drift-diffusion comparisons.
The extended runner has its own box projection path.

## Preparing the MOS comparison

For an already emitted five-stage IdVg or IdVd directory, create a fresh
comparison input directory using the opt-in helper. Keep the emitted
directory unchanged.

```sh
python scripts/diagnostics/prepare_trenchgate_nmos_dc.py emitted_mos prepared_mos
```

Run the five numbered JSON decks in order from the prepared directory
with the same Release runner and linear solver as the control. The helper
uses `solver.recombination_volume_policy = "material_local_box"` for all
five stages and enables `sweep.vtk_box_transport` in the final sweep.
The first setting changes the SRH and Auger integration volumes and
requires a new self-consistent solution. The second changes the reported
fields. To isolate recombination, use box output in both runs and change
only the volume policy. The helper does not modify the common deck emitter,
the high-field cutoff, PhuMob screening parameters or contact work functions.
The two-terminal diode and the extended breakdown sequence have separate
preparation paths. Check their emitted volume policies independently.

## Node field and reference precision controls

Run the diagnostic from a supported comparison environment with NumPy.
The native input must have its matching DF-ISE grid next to it. Add
`--diode` for the single transport region.

```sh
python scripts/diagnostics/compare_trenchgate_nmos_fields.py mesh.json plot.vtu bias.dat --field-controls
python -m unittest discover -s tests/regression -p 'test_trenchgate_field_controls.py'
```

The extra `ElectricField` entries `vela_potential` and `reference_potential`
evaluate the same reconstruction using the two potential arrays. The
second isolates the reconstruction error. The original VTU comparison
still determines the exit status. The diode reference gives a magnitude,
so it cannot verify direction.

Use the complete triangular grid for the geometric weights, including
omitted metal cells. For edge e of triangle T, let Q(T,e) be half the
edge length times the one-sided dual face length averaged over the two
endpoint bisector constructions in AverageBox. Form the edge weight

    w(e) = sum over incident T of [ Q(T,e) + sum over f in T of Q(T,f) ].

Restrict the difference stencil to edges in the target material region.
For unit direction u from i to j and length L in micrometers, minimize
the weighted sum of squared differences between E dot u and
`1e4 * (potential[i] - potential[j]) / L`. This estimates V/cm.
This empirical output reconstruction does not change the solver field,
ionization driving force, continuity flux or metal boundary conditions.

For avalanche generation, use `avalanche_review` on aligned regional
arrays at matched bias, with the original absolute and relative tolerances.
The three native solutions use double, extended and higher precision.
The helper reports all six comparisons, each normalized against its own
reference. A DP failure is flagged as precision sensitive only if both
higher references differ from DP, agree with each other and agree with
Vela. Keep the original failure and all disagreements for review.
An extended-precision restart can check local numerical sensitivity.
An independent sweep is needed to assess continuation history.
