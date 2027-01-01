# Reference TCAD regression tests

## CTest tiers

Every registration has one execution tier in addition to its existing device
and feature labels. The [tier rules](../../cmake/CTestTiers.cmake) apply to
explicit tests. Catch2 discovery labels individual native tests as smoke.

| Selection | Additional coverage |
| --- | --- |
| smoke | Native tests, CLI and input checks, PN2D zero bias, ABA Poisson and Gate Contacts solver checks |
| standard | Remaining integration tests, SDE, PN2D sweeps and mesh controls, BVMethods, IGBT IV, DD/DG transfers and output curves, SimpleMOS and PN/BJT/MOS isothermal sweeps |
| full | SLOT and STI LDMOS, Templates D5, IGBT BVoff and its rename check, four TrenchGate NMOS cases |

Run the [tier driver](../../scripts/run_ctest_tier.py) from the repository
root after building all targets. It includes each preceding tier and uses
one CTest invocation for execution. A direct `ctest -L '^full$'` selects
only the additional release tests and their fixtures. An unfiltered
`ctest` runs all registered tests, including any heavy tests.

```powershell
cmake --preset windows-ucrt64-release-sentaurus2022 -C cmake/CTestDaily.cmake
cmake --build --preset windows-ucrt64-release-sentaurus2022
python -m scripts.run_ctest_tier standard --build-dir build-release/sentaurus2022 --parallel 4
```

Use the project runtime dependencies including oneMKL and pinned Gmsh.
Set `VELA_MKL_RT_LIBRARY` to the oneMKL runtime and limit solver and BLAS
threads to one per test. Use `smoke` for a quick run or add `--check-only`
to inspect the exact selection. On Windows the driver places temporary
test files under `Testing/tmp` in the build tree to keep HDF5 paths short.
The daily configuration registers both
MOS reference tests together. The tier filter excludes Templates D5.
For release qualification use [the VM package action](../../docs/office_vm_workflow.md#release-qualification).

Push, pull request and manual `all` runs share one 60-minute CTest step
within the 120-minute job. Four CTest slots are independent of the two
compiler jobs. The existing fixture dependencies, resource locks and
serial rules remain active. Targeted manual runs keep their family labels.
The workflow reports elapsed test time and warns at 50 minutes on completion.
A timeout fails the run.

Inspect `ctest-tiers.json` for the per-tier registrations, `ctest.xml` for
the JUnit results and `ctest-coverage.json` for elapsed time and discrepancies.
The driver checks required registrations, fixture expansion and explicit
dependencies before execution and counts repeated test names separately.
Missing, unexpected, skipped or failed results fail the tier run.

`poisson_arithmetic_probe` runs the built CLI against a small semiconductor
fixture, checks the read-only arithmetic export against production binary128
residuals, preserves inputs and existing output files, and rejects unsupported
Fermi statistics. The numerical material/Poisson tests also check sub-ULP charge
and dielectric responses against the physical Jacobian. These tests do not
qualify a full split-state IALMob/Auger/avalanche Newton path.

`python -B tests/regression/test_slot_newton_stabilization.py` checks that the
two independent SLOT stabilization controls preserve physics and acceptance
settings, reject invalid enabled scales, and do not overwrite existing evidence.
Numerical four-arm evidence is recorded separately in the validation reports.

The SLOT IdVd driver tests (`test_run_slot_ldmos_idvd.py`) cover the optional
`--gate-step-policy adaptive --gate-only` route, including the Fermi Poly
predictor advisory monitor. `GATE_BIAS_WARNING_THRESHOLD_V=0.1` writes a warning
for every larger bias change; it does not reject or clip the prediction. The
adaptive policy retains its separate 0.25 V maximum. Neither value is a device
acceptance tolerance: prediction must still pass Poisson preparation and full
Newton qualification. Tests cover repeated warnings, continuation from a
qualified nonzero gate bias, and halving the actual failed span. An optional
explicit cap in the generic policy is also tested, but is not applied by the
Fermi gate route.
Mocked continuation to 5 V establishes control flow only, not numerical
qualification. Existing frozen campaign directories are not updated by changes
to the source driver.

This directory contains Python regression tests for checked-in cross-TCAD
fixtures, import/conversion tools, comparison scripts, and validation report
contracts.  Device-level reusable inputs live under `reference_tcad/`; the
repository no longer ships a separate set of uncalibrated engineering example
decks.

The Python regression environment needs NumPy, Pillow, h5py, and jsonschema. On Ubuntu,
install `python3-numpy python3-pil python3-h5py python3-jsonschema` and use `/usr/bin/python3`
for CMake/CTest so that it sees the apt-installed modules. The C/C++ HDF5
development library alone does not provide the Python `h5py` module.

SDE modeling regressions additionally need the external Gmsh 4.15.2 Python
wrapper, shared library and CLI. The jobs in `.github/workflows/ci.yml` prepare them with
`scripts/prepare_sde_external_gmsh.py` using the versions and SHA-256 hashes in
`configs/sde_external_runtimes.json`; this exports `VELA_GMSH_PYTHON`,
`VELA_GMSH_LIBRARY` and `VELA_GMSH_EXECUTABLE` to later CI steps. On Ubuntu,
install `libglu1-mesa python3-venv` for that runtime and `patchelf` for the
Linux package relocation regression and offline package assembly. The
apt-installed `python3-jsonschema` supplies its transitive Python dependencies;
the isolated offline package instead uses the six pinned wheels in
`configs/sde_offline_inputs.json`. No additional C++ link dependency is required
for this modeling path.

For local Windows regression builds, install the UCRT64 `python-numpy`, `python-pillow`, and
`python-h5py` and `python-jsonschema` packages and pass
`-DPython3_EXECUTABLE="$(cygpath -m /ucrt64/bin/python.exe)"` to CMake from the
MSYS2 shell. Check imports with `/ucrt64/bin/python.exe` as well: an unpinned
CMake search can select the hosted runner's separate Python installation even
when the shell's `python` is UCRT64.

On Windows, a `h5py.defs` DLL "procedure not found" error can also indicate a
feature mismatch within the same HDF5 DLL name. The
[ROS3 import repair record](../../docs/validation/h5py_ros3_dll_repair_2026-10-25.md)
documents an h5py package importing ROS3 symbols from an HDF5 build without
ROS3. Rebuild/install the binding against the actual HDF5 feature set; preserve
the import failure as a failure until repaired. Do not turn it into a test skip.

Sentaurus frontend tests require full JSON Schema validation, including nested
properties. Missing `jsonschema` is an environment failure, not a reason to
silently fall back to top-level structural checks.

LDMOS linked-input manifests retain byte-exact SHA-256 checks. The repository's
`.gitattributes` specifies the originally qualified LF or CRLF form for each
checked-in dependency; do not replace hashes or normalize bytes in the digest
function to make a platform-specific mismatch pass.

The `ialmob_element_avalanche_probe_protocol` test checks the diagnostic
`ialmob_element_avalanche_probe` SI contract, explicit source shares, output
derivative columns and rejection of unsupported temperatures/RefDens. Full local
chain-rule differences (including live mobility and both carrier statistics) are
in `test_impact_ionization` under `[element-density]`. These probe checks do not
qualify coupled SLOT avalanche or BVDS continuation.

Run the main reference-tool checks from the repository root:

```bash
python -m unittest tests.regression.test_reference_tcad_tools
ctest --test-dir build --output-on-failure -R reference_tcad_regression
```

Many reference cases have additional focused test modules in this directory.
Each case README or machine-readable `*_reference.json` inventory identifies
its authoritative scripts, reports, and acceptance boundary.

The `sd-sim` CLI defaults to binary VTU. CTest explicitly requests ASCII VTU
for PN2D zero bias, the U-2022.12 Gate contacts, Schottky IV, Bank-Rose and
BGN partition cases, and BJT M1. Binary reduced the combined size of published
VTUs by less than 20% in each of those cases. The synthetic PN2D concurrency
matrix also uses ASCII. Its encoding-equivalence test exercises the binary
default and both explicit encoding flags.

CTest enables `--tdr-format=hdf5` for the PN2D, BVMethods, U-2022.12
device reference and SLOT LDMOS simulation cases. Each successful
simulation validates the HDF5 signature and the final accepted stage, point
and electrode biases in the run manifest. PN2D and BVMethods runners that
use temporary case directories retain the TDR in their report directory.
The package's RHEL 8 PARDISO smoke also checks final TDR export.

Builds with the native Ogawa backend register two additional regressions.
`sdevice_tdr_format_solves` runs the same PN2D zero-bias inputs as DF-ISE,
HDF5 v16, and Ogawa v17. It checks both output encodings, crossing them for
the two TDR inputs, and compares terminal current and spatial fields.
`sdevice_dfise_tdr_roundtrip` converts a PN2D mesh and a small Si/oxide
mesh with an explicit interface to both TDR formats and back to DF-ISE.
It verifies nodal doping species, units, connectivity, regions, contacts,
and interface ownership, and solves both returned PN2D meshes.
The fixture adapter exercises two-dimensional nodal input exchange.
Neither test needs Sentaurus executables or a native TDR conversion license.

## Checking full CTest coverage

After building the test binaries, capture the inventory and the JUnit report
from the same build and configuration. For example, in a Linux shell run

```bash
ctest --test-dir build --show-only=json-v1 > build/inventory.json
ctest --test-dir build --no-tests=error --output-on-failure --output-junit "$PWD/build/suite.xml"
python3 scripts/ctest_coverage.py build/inventory.json build/suite.xml build/coverage.json
```

Keep the CTest exit status as well as the coverage result. The checker
counts all occurrences of repeated test names. An empty report, missing
or extra occurrences, skipped tests and failures all fail this strict check.
For a subset, apply the same selection to both CTest invocations.

## PN2D Release regression

The `CI` workflow includes PN2D in the full Release CTest run on every push and
pull request. To run only PN2D manually, open **CI** under **Actions**, choose
**Run workflow**, select the branch and set `suite=pn2d`. Choose `all` to include
the full Release suite and SDE offline package qualification.
The default branch must expose the workflow before GitHub offers manual runs.
With GitHub CLI, use `gh workflow run ci.yml --ref <branch> -f suite=pn2d`.

The `sdevice_solve_continuation` test runs the PN2D IV reference through
`sd-sim` on a 0 to 0.5 V grid with 62.5 mV spacing. It compares a single
sweep with a split at 0.25 V, including both samples at the join. It checks
accepted currents and the final potential and carrier fields with relative
tolerance 1e-6, absolute floors 1e-20 A/um and 1e-8 V for current and
potential, and no density floor. A reverse branch to 0.125 V followed by
Load must reproduce the split forward curve and final fields exactly.
Changing the directory and CMD basename must also preserve these results.
The same checks cover 0 to 80 mV in 20 mV steps, split at 40 mV with a
branch to 20 mV, with and without extrapolation. The resumed sweep must
reuse the accepted junction and retain the predecessor from the original
branch. This checks repeatability across segments, not absolute current accuracy.
See [the continuation test](check_sdevice_continuation.py) for the generated
Solve programs and `max_abs_errors.json` for the measured differences.

PN2D uses the shared Release build, `sentaurus_u2022_12` constants and the checked-in
[reference archive](../../reference_tcad/pn2d_sentaurus2018/ci/README.md).
It runs equilibrium, the complete IV and compensated BV sweeps, and both
compensated sweeps for all eight M3 variants through `sd-sim`. It checks the
requested biases, current and conservation gates, and saved spatial fields.
The CI runner passes `--field-snapshot STAGE:VOLTAGES` for spatial comparison
and the final device plot. A VTU file is expected for each selected bias. The
solver still runs the complete CMD sweep and checks all required current
points. See the [SDevice output contract](../../docs/sentaurus_sdevice_workflow.md).
The IV, BV and variant simulations select compensated state with
`--two-terminal-population --compensated-population`. D1, D2, G1 and G2
also select `--allow-mixed-extended80` for their extended-arithmetic CMDs.
This preserves the qualified mixed linear and state path. The variants
request terminal balance, continuity
balance, and transport reports through `--diagnostic`. The BV case derives
its qualified avalanche bundle on the non-obtuse mesh. The archive retains
the historical sidecars for comparison.
The compensated BV and all sixteen M3 sweep CTests select UMFPACK when CMake
finds it. Builds without UMFPACK run those same cases and acceptance checks
with Eigen SparseLU.
The two obtuse-mesh CTests run both pinned meshes through the default
`sd-sim` entry point with assembled Delaunay edge weights and the complete
SG/GSS-Laux source configuration. Both compare 400 exact nonzero bias points
and enforce a 1% current-error limit and the existing fitted-knee and
current-closure checks. Each also perturbs its mesh again and checks E407.
The SDE test generates and reimports the PN2D mesh twice with pinned Gmsh.
The job uploads JSON reports and logs as `pn2d-release-regression`.

For a local Linux run with the build dependencies and Gmsh runtime above:

```bash
cmake -S . -B build-pn2d -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DPython3_EXECUTABLE=/usr/bin/python3 \
  -DVELA_ENABLE_PN2D_CI=ON -DVELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12
cmake --build build-pn2d --target sd-sim vela_example_runner --parallel 2
ctest --test-dir build-pn2d --output-on-failure --no-tests=error -L '^pn2d-ci$'
```

`sdevice_e2e_gates` runs the qualified Schottky execution deck and four
BVMethods deck checks from
[pinned TDX GRD/DAT fixtures](../../reference_tcad/sdevice_check_only/manifest.json).
It also checks rejection of the original TransportModels deck with thermal
boundaries. The isothermal DD Id-Vd adaptation has a separate numerical test.
The test uses `vela device --check` and requires no external reference directory.

`simplemos_evidence_archive` checks the selected historical evidence, archive
manifest and safe restoration with temporary fixtures. It needs no VM access;
full external archive verification is a separate explicit command documented in
[the recovery guide](../../reference_tcad/simplemos_sentaurus2022/local_evidence_20260930/README.md).

Generated TDR, VTK, accepted-state, and log files remain under ignored
`build*/reference_tcad/` directories.  Tests should use checked-in neutral
inputs or explicitly generated temporary fixtures and must not present
synthetic smoke data as commercial-tool calibration evidence.

SimpleMOS historical M9/M10/M12 and M30-M46 checks validate original report
and artifact bytes against archived source provenance, not the evolving live
source tree. See `tests/fixtures/simplemos_historical_sources/README.md` for
the 132 recovered source revisions and the one explicitly unrecovered source
hash shared by M33/M35/M37. The archive-integrity test asserts this gap; it does
not imply complete historical reproducibility. Current solver qualification
uses numerical/property tests and a separately sealed engineering campaign.

The opt-in SLOT neighboring-row recovery properties are covered by
`test_slot_local_row_repair.py` in the `slot_ldmos_loadline_continuation` CTest:
disabled mode performs no work, patch selection preserves all violating rows,
connected weak neighbors remain in the patch, backtracking checks spillover
across the full active row set, and row descent cannot override the original
global screen. Unscreened trials are never selected. The separate
`--predict-boundary` option ranks same-carrier neighboring rows by finite-difference
response, expands in the first cycle within the existing eight-DOF cap, and reuses
already evaluated columns; it does not change any acceptance threshold.
Synthetic callback tests verify
proposal logic only; real-device qualification still requires the unchanged
Newton solve, full row audit and bound evidence.

The retired custom NMOS, coarse7x3, Minimal6, and skewed-Tri3 reference cases
are no longer regression inputs. Import/contact and mesh invariants remain
covered using temporary data and retained fixtures. Shared avalanche helper
tests are `test_sentaurus_avalanche_replay.py` and
`test_sentaurus_avalanche_controls.py`; the standalone contact override test
is `test_sentaurus_contact_overrides.py`.

The `slot_ldmos_noavalanche_continuation` CTest entry includes guarded Poly
restart helper tests. For the SLOT continuation script, the opt-in
`--restore-poly-equilibrium` flag requires carrier corrector passes and a local
continuity audit. It prepares isolated source-free PolySilicon candidates only;
full coupled convergence, final all-active row checks, and update-history
qualification remain mandatory. Unsupported profiles are rejected rather than
silently projected. See the [2026-09-22 SLOT evidence](../../docs/validation/slot_ldmos_high_voltage_resume_2026-09-22.md).

`slot_ldmos_idl_configuration` checks the independent IDL Bennett-Wilson
material bundle, a cold zero-bias start, and rejection of incomplete continuity
proof. Run directly with `python -m unittest tests.regression.test_slot_idl_configuration`.
The numerical path is deliberately separate: `scripts/run_slot_ldmos_idl.py`
requires the archived SLOT mesh/native geometry resources and a specified runner.
It starts without a saved state, establishes Vd=0.1 V, then sweeps Vg to 5 V.
Density/poly restart operations provide candidates only; acceptance requires
the original complete Newton, active-row and global-closure gates. This IDL
material bundle must not silently replace the historical BVDS materials.

The separate IdVd package is checked with
`python -m unittest tests.regression.test_slot_idvd_configuration`.
`scripts/run_slot_ldmos_idvd.py` starts cold, establishes Vg=5 V at Vd=0,
then follows the supplied native drain samples with at most 1 V intermediate
steps. It freezes resources and the runner, bounds child and total runtimes,
halves a failed interval at most three levels, and accepts only original
full-device gates. It deliberately does not reuse the Boltzmann IDL poly reset.
Its `goal_reached` means completion of the qualified voltage path; current
agreement with Sentaurus is separately reported at identical drain biases.
`test_run_slot_ldmos_idvd.py` checks that a successful process with a rejected
device state cannot become a retry parent; it uses mocked rows and is not
numerical qualification.

The opt-in `--drain-initialization secant` uses the two most recent qualified
drain states, with a target/history step ratio in (0,3]. The default remains
`warm`. A failed secant solve gets one same-target warm attempt before the
existing bounded bisection; an out-of-range ratio uses warm initialization.
Rejected states never enter either parent history. The Fermi split-QF/log-density
predictor is an unqualified guess and does not change the constitutive model.
`--drain-import-summary` checks the last two saved states of a completed batch
against full-gate IV records, hashes, physical inputs and Vg=5 V contact metadata.
Imported records are separate from new records; this check is not an independent
numerical re-solve. `--drain-stop` limits the requested segment to an exact native
sample (default 60 V). For imported/short runs, `goal_reached` refers only to that
requested segment, as recorded by `requested_drain_segment_qualified`.
Run the corresponding control, predictor and configuration tests with:

```text
python -m unittest tests.regression.test_run_slot_ldmos_idvd tests.regression.test_slot_idvd_secant_predictor tests.regression.test_slot_idvd_configuration
```

The explicit `--gate-initialization fermi_poly_poisson` option adds an isolated
Poly Fermi bias predictor and a `preserve_initial` Poisson stage before each
gate-point full Newton solve. The default remains `none`. Predictor/Poisson
states never enter the accepted records or become retry parents, and the drain
stage retains full transport Newton without this equilibrium initialization.
All substage time and failures count toward the same campaign budget. The
driver regression covers the handoff, rejection isolation and gate-only scope.

`python -m unittest tests.regression.test_slot_fermi_poly_predictor` checks the
explicit Fermi Poly rigid-bias initial guess: preserve occupation arguments,
densities and unselected nodes, and reject unsupported packed coordinates.
`scripts/slot_fermi_poly_predictor.py` does not qualify a state or change the
production IdVd driver. Its output requires Poisson/coupled requalification;
it does not apply a Boltzmann density reset to a Fermi configuration.

The `slot_ldmos_loadline_continuation` test covers the SLOT-specific independent
device load-line driver, `scripts/run_slot_ldmos_loadline_continuation.py`.
It freezes R=1e12 ohm*um, a 1e-6 V load-line tolerance, and the original SLOT
all-active-row/global-closure gates. `--initial-inner-bias` is the device voltage;
`--outer-targets` are supply voltages. A seed is requalified before use. Each new
device bias needs actual coupled Newton updates, and each external acceptance
requires byte-identical circuit confirmation. A changed confirmation state stops
incomplete; it cannot inherit the previous proof.

Choose a short, fresh ignored `--output-dir`. `--resume` requires identical input
files, solver/helper code, runner, solver/thread environment, request, and budgets.
It validates saved evidence and does not repeat completed solves. Numerical
failure permits bounded inner/outer step reduction; missing runtime files,
corrupt proof, or resource/environment changes stop the campaign. This entry is
qualified only for the documented SLOT profile, not a general circuit solver or
proof of original AvalDensGradQF parity. See the
[2026-09-23 review](../../docs/validation/slot_ldmos_loadline_review_2026-09-23.md).

The Catch2 `test_split_dd_runtime` target includes `[split_sg_diagnostics]`
properties: equilibrium with unequal carrier-specific population prefactors,
sub-ULP driving forces, edge-orientation reversal, common-ni fallback and explicit
unavailability for edges without transport support. Diagnostics must leave the
production residual, current and low coordinates unchanged. Its 200-digit SG
reference holds production mobility fixed and does not qualify a device state.

### BVMethods full breakdown CI

Enable `VELA_ENABLE_BVMETHODS_CI=ON` in a Release build with
`VELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12`. Build `sd-sim` and
`vela_example_runner`, set `VELA_MKL_RT_LIBRARY` to the installed oneMKL runtime
and expose its dependencies through the platform library search path. Run
`ctest --test-dir <build> --output-on-failure --no-tests=error -L "^bvmethods-ci$"`.

The CTest fixture stages the SHA-256-pinned DF-ISE pair in
[`reference_tcad/sdevice_check_only`](../../reference_tcad/sdevice_check_only/manifest.json).
For a fresh export with the qualified TDX and original TDR, configure
`-DVELA_BVMETHODS_TDX=<tdx-executable>` and
`-DVELA_BVMETHODS_TDR=<n1_msh.tdr>`. The fixture calls
`tdx -dd -M 0 -S 0 n1_msh.tdr n1_msh` and checks the output hashes against the
same manifest. The GitHub runner uses the pinned files directly.

The test runs a staged U-2022.12 BVMethods CMD through `sd-sim` with
single-thread PARDISO. The `bvmethods_ci_full_bv` CTest registration enables
same-state Tri3 evaluation reuse with `VELA_BVMETHODS_REUSE_TRI3_EVALUATIONS=1`.
The CMD lists its five exported fields and the
frontend selects the qualified Tri3 operator from the device, mesh and bias
control. The original CMD serves as a native reference and is viewable in SDS.
The test checks the stage chain, the original
drain current stop, the interpolated BV, the native 0-100 V current curve and
the accepted-point numerical checks. The native curve is bounded at 100 V. Its interpolated current gate is 2%
with a 1e-12 A/um denominator floor. BV uses the first 1e-4 A/um
crossing and a 0.5% tolerance against the qualified 6.673833 V anchor.
Reports, including the effective stage configurations, are written to
`<build>/bvmethods-reports/`.
The full scan retains the accepted sweep rows and their physical diagnostics
in `full-bv-accepted.csv`. In `full-bv.json`, `both_report_failures` counts
points failing both row and global checks. `BV_bracket_points` gives the two
one-based row numbers used for interpolation. `BV_bracket_continuity_satisfied`
requires both checks to be active and satisfied at both points. Report-only
violations remain visible even if the curve passes. An accepted point that
violates an enforced gate or has contradictory diagnostic flags fails the test.

The shared fixture also supplies `bvmethods_ci_ABA_poisson`,
`bvmethods_ci_ABA_coupled`, and `bvmethods_ci_voltage2current`. The versioned
[method references](../../reference_tcad/bvmethods_sentaurus2018/u2022_12_20261117_methods/reference.json)
use native U-2022.12 runs on the same mesh and material inputs, with BTBT off.
The two ABA regressions check the physical integral stop and its crossing
bracket. The switched run checks the 6 V handoff, current tracking, KCL and
current-interpolated BV. Reports use separate subdirectories for the three
methods.

## SDevice numerical reference regressions

Enable `VELA_ENABLE_REFERENCE_U2022_CI` to register `reference_u2022_gate_contacts`,
`reference_u2022_schottky_iv`, `reference_u2022_schottky_bank_rose`,
`reference_u2022_schottky_bgn_partition`,
`reference_u2022_bjt_m0`, and `reference_u2022_bjt_m1`.
Use `ctest --test-dir <build> -N -L '^reference-u2022$'` to check registration
for the configured source revision. These tests use the built `sd-sim` with
the U-2022.12 constants profile. CI enables the group in its full suite and
exposes `suite=reference-u2022` for a manual run.

Gate checks zero barrier, +0.55 V and -0.30 V barriers, and both zero and
nonzero work-function offsets against the frozen analytical flat-band references.
The Gate regression CMDs use `Math { PlotExplicit }` and `Plot { Potential }`
to write only electrostatic potential. Each CMD runs with its PAR and GRD/DAT
inputs, without a separate numerical configuration file.
It checks 41 surface potential snapshots per CMD and brackets the flat-band
crossing. The flat-band voltages, signed barrier shifts and zero work-function
shift must each agree with their reference values within 1 mV. The
[Gate manifest](../../reference_tcad/gate_reference/ci_u2022_12/manifest.json)
pins a GRD/DAT mesh generated from `gate_sde.cmd` using Gmsh 4.15.2.

The [Schottky manifest](../../reference_tcad/schottky_charon_sentaurus2018/ci_u2022_12/manifest.json)
and [BJT manifest](../../reference_tcad/genius_bjt_sentaurus2022/ci_u2022_12/manifest.json)
pin the tested CMDs, parameter overrides and normalized reference currents.
The BJT manifest preserves the original BJT M0 numerical sidecar as reference evidence.
The runner selects the bundled `bjt-m0-v1` profile.
Schottky reuses the existing TDX GRD/DAT export. The BJT
GRD/DAT files serialize the validated neutral mesh and species concentrations.
Checksums use LF line endings. The tests run without Sentaurus, TDR or Gmsh.

Schottky checks the complete 0-to-1 V forward sweep against 24 native
positive-bias points (0.02 dex), monotonicity, and terminal current balance.
Its numerical settings are derived from the CMD and the classical Schottky
voltage-sweep strategy. The CLI requests terminal balance explicitly.
The separate Bennett-Wilson regression runs both endpoints of `Bgn2Chi` on
the same mesh. It also checks the zero-bias anode potential to 0.1 mV and
the +1 V current to 0.1% against the pinned native curves.
BJT M1 initializes at 0 V, ramps the base to 0.70 V, and compares both terminal
balance and all 31 collector output points through 3.0 V. In the 0.5-to-3.0 V
window, each terminal current and the current gain must agree to 0.05 dex.
The CMD and the supported Fermi bipolar voltage-sweep strategy define the
solver settings. The test requests `--population-linear-defect eft` for the
original-system linear defect calculation. The archived `bjt-m1-v1` profile
remains available and produces the same numerical decks for this CMD. The test records the requested collector points in CSV.
`sd-sim` publishes only the final
collector field, with intermediate runner artifacts in the report directory.

The BJTcurrentBC execution CMD omits the two misspelled `ErrReff` entries
from the native input. These entries did not contribute to its earlier Vela
stage settings. The native input hash remains pinned in the reference manifest.

BJT M0 uses the same GRD/DAT mesh and retains Boltzmann statistics and SRH.
Its CMD explicitly selects Bennett-Wilson, with coefficients from the archived
T-2022.03-SP2 PAR, to reproduce the native M0 default.
It runs through `sd-sim` in Unit potential-density coordinates and requires
the 0.70 V base stage, all 31 collector points, finite terminal currents,
active-region current signs, and the existing KCL limits. It reports current
and gain differences against the archived T-2022.03-SP2 M0 curve for
characterization. The M1 0.05 dex gate applies to its own U-2022.12 reference.

Enable `VELA_ENABLE_TRANSPORTMODELS_IDVD_CI` to register the TransportModels
qualification test while the full-sweep solver is being validated. It compares
the isothermal DD Id-Vd sweep at Vg = 1 V against 21 archived T-2022.03-SP2
output points. See the
[TransportModels fixture](../../reference_tcad/transportmodels_sentaurus2022/ci_u2022_12/README.md)
for the input provenance, step controls and current acceptance criteria.

The DD Id-Vg test `reference_u2022_transportmodels_idvg` is enabled by default
for fresh `sentaurus_u2022_12` builds with oneMKL PARDISO. Its 21 comparison
points use unit-scaled electrostatic potential and carrier concentrations,
with compensated state arithmetic on the three deep-off points.

### Comparing two SDevice frontends

Use [the baseline recorder](../../scripts/sdevice_baseline.py) for a pair of
isolated builds with the same solver, material inputs, constants, backend,
thread settings and CTest options. The recorder retains intermediate files.
It forwards check-only invocations without counting them as numerical runs.
Each successful CMD gets a separate directory, including multiple commands
within a single CTest. Use fresh output directories for each trial.

The following Bash fragment runs once per build. Set `build` to a configured
build directory, `records` to a fresh absolute output directory and `tools`
to the checkout containing the recorder. This lets the unchanged reference
use the same recorder. Use a dedicated build because the project include
setting persists in its CMake cache.

```bash
set -euo pipefail
cmake -S . -B "$build" -DCMAKE_PROJECT_INCLUDE="$tools/cmake/SDeviceBaseline.cmake"
cmake --build "$build" --target sd-sim vela_example_runner vela_example_runner_extended80
mkdir "$records"
export VELA_BASELINE_DIR="$records"
export VELA_BASELINE_ARCHIVE="$(realpath "$build/bin/vela_sdevice.pyz")"
export VELA_SDEVICE_PYZ="$tools/scripts/sdevice_baseline.py"
cases='^(pn2d_ci_|bvmethods_ci_|reference_u2022_|slot_ldmos_.*_sdevice$|trenchgate_igbt_.*_sdevice$)'
ctest --test-dir "$build" -R "$cases" -E '^pn2d_ci_sde$' --show-only=json-v1 > "$records/inventory.json"
ctest --test-dir "$build" -R "$cases" -E '^pn2d_ci_sde$' --no-tests=error --output-on-failure
unset VELA_BASELINE_DIR VELA_BASELINE_ARCHIVE VELA_SDEVICE_PYZ
```

Keep both CTest exit codes and review skipped tests. Check that the inventory
contains the intended cases. Registration depends on enabled options.
Compare the two record directories using the reference inventory.

```bash
python scripts/compare_sdevice_baselines.py "$before" "$after" "$before/inventory.json" "$report"
```

The comparison requires matching invocation counts, recorded input digests,
solver settings, per-stage decks, accepted counts, voltage endpoints, raw
stage CSVs and final VTU. It reports missing, unexpected or changed cases and
rejects damaged captures. For SLOT, temporary directories vary between runs.
The separate `relocated_inputs` result requires each geometry path to match
the recorded binding. The comparison substitutes its role and SHA-256 digest
for only that JSON string and checks every remaining byte. The original
deck digests remain in the report. The linear solver override records the request.
Check the build and solver logs for actual runtime availability. CTest
retains its existing physical reference checks. A byte difference requires
inspection, including generated paths and output formatting. State archives
and diagnostics remain available for separate fixed-state analysis. Keep
these recordings private and outside version control.

For top-level spatial `CurrentPlot` requests, the recorder stores the parsed
requests and SHA-256 of `current_plot.json` in the versioned `current_plot`
entry of `baseline.json`. The comparator checks the manifest and output
index links, PLT filename and row offsets, selected times, and accepted
indices against the original CSV rows, including rejected steps. Changes
to values, units, coordinates or availability change the recording. The
hash includes formatting. A missing requested report, damaged capture or
non-finite JSON number fails validation. Explicit unavailable statuses are
compared and still require review for physical acceptance.

Runs without spatial requests need no measurement file. Older recordings
without the identity are labelled `legacy_unverified` in the summary and
rejected if they contain measurement requests or reports. Use the same
recorder on both builds when refreshing a baseline.

When comparing different invocations, retain the original profile name
and command arguments. The three BJT runs now use
`--population-linear-defect eft`. M0 and the held-current reference also
request `--bipolar-population`.
The ABA and voltage-to-current tests request `--coupled-operator tri3_qf`,
`--basic-state-plot` and `--diagnostic solver-history` explicitly. The four TransportModels sweeps use
`--mos-box-transport`, with compensation requested explicitly for the
additional deep-off control. The SingleDevice regression supplies
`--mos-box-transport --dg-interface 0.0201099255 2.596802987 2.596802987`.
These values reproduce that reference only. Verify both gate sweeps and
the intervening frozen Load. Check the SLOT BVDS and IdVg bindings by
file role, including their distinct material inputs.
For scoped inputs run `sdevice_cmd_parser`, `sdevice_materials`,
`sdevice_deck_emit` and `sdevice_orchestrator`. Check the mesh targets
and per-region parameter sources, including decimal differences below
binary64 precision. A change of CMD or PAR changes input identity, so
compare the physical fields, curves and solver states independently of
the unchanged-input regression.
The old profile names still resolve. The comparator treats profile identity as
part of the run. Compare deck, curve, field and state data separately
when qualifying a migration from named to explicit controls.

The recorder saves stage threads and selected runtime controls in
`numerical_environment.json`. Match `VELA_LINEAR_THREADS`, `MKL_THREADING_LAYER`,
`MKL_CBWR`, `MKL_DYNAMIC` and `OMP_DYNAMIC` when reproducing a run. In particular,
the PARDISO reference scripts set `MKL_THREADING_LAYER=SEQUENTIAL` in addition
to a thread count of one. The comparison reports these settings separately
from the artifact status. Missing settings on one side give an incomplete
environment comparison. Two older recordings preserve their previous report.

For a stricter check, compare the stage state arrays and all CSVs retained
by the recorder. This optional step needs `h5py` and a fresh report directory.
Use the same pair of recording directories as above. Supply both dedicated
build trees to also compare the solver traces still on disk.

```bash
python scripts/compare_sdevice_states.py "$before" "$after" "$new_report_dir" \
  --trace-roots "$before_build" "$after_build"
```

Each command must have a unique identity within its CTest, based on input
digests, profile and linear solver override. The check compares HDF5 dataset
names, types, shapes and value bytes, including integer state words and low
parts. Container layout and HDF5 attributes are outside this comparison.
All top-level CSVs are compared byte for byte. Missing states, unmatched
commands and ambiguous identities fail the check.

When retiring named numerical profiles, first review the strict comparison
and the recorded command arguments. The strict report continues to mark
profile changes as `changed`. To verify the corresponding state archives,
supply a JSON array in `--profile-migrations`. Each entry identifies a single
reference invocation by CTest name, original CMD digest and profile. For
example, replace the example digest with the recorded `inputs.cmd` value.

```json
[{"case": "sample", "cmd_sha256": "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef", "profile": "old-v1"}]
```

```bash
python scripts/compare_sdevice_states.py "$before" "$after" "$new_report_dir" \
  --profile-migrations "$reviewed_changes" --trace-roots "$before_build" "$after_build"
```

This permits only the listed transitions to an unnamed configuration. Each
entry must be used exactly once. The tool validates the recorded decks, curves
and final fields, then requires equality of every other effective baseline
field before comparing states, CSVs and optional traces. The CSVs use the
reference identities. A successful comparison saves both identities and
the original request in `profile-migrations.json`. Keep the inventory and
environment checks from the strict report. The archive check cannot detect
a CTest missing from both directories or verify CLI arguments by itself.

Omit `--trace-roots` when intermediate runner logs were removed. With this
option, each retained stage log must match the recorded manifest on its own
side. The report compares ordered solve, step control, external circuit,
Newton and density-gradient messages without logger prefixes. Check
`traced_commands` and `trace` in `summary.json` for actual coverage. A matching
subset cannot establish equality of unrecorded iterations.

### DG reference tests

The CMake options below are off by default for local configurations. The
full Release configuration in the `CI` workflow sets them as shown.

| Test | CMake option | Full Release CI | DG coupling used by CTest |
| --- | --- | --- | --- |
| `reference_u2022_transportmodels_dg_idvd` | `VELA_ENABLE_TRANSPORTMODELS_DG_IDVD_CI` | On | `monolithic_box` |
| `reference_u2022_transportmodels_dg_idvg` | `VELA_ENABLE_TRANSPORTMODELS_DG_IDVG_CI` | On | `outer` |
| `reference_u2022_singledevice_idvg_linear` | `VELA_ENABLE_SINGLEDEVICE_IDVG_CI` | On | `monolithic_box` |

The two monolithic selections are set by CTest. See the
[TransportModels fixture](../../reference_tcad/transportmodels_sentaurus2022/ci_u2022_12/README.md)
and the [SingleDevice fixture](../../reference_tcad/singledevice_sentaurus2018/ci_u2022_12/README.md)
for the bias ranges and acceptance gates.

### Running the U-2022.12 group locally

BJT and TransportModels use single-threaded oneMKL PARDISO. Set `VELA_MKL_RT_LIBRARY` to the
absolute path of the installed MKL runtime. Schottky uses UMFPACK when
available and Eigen SparseLU otherwise, as does Gate. Configure and run the opt-in group
with a Release build:

```bash
cmake -S . -B build-u2022 -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DVELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12 \
  -DVELA_ENABLE_MKL_PARDISO=ON -DVELA_ENABLE_REFERENCE_U2022_CI=ON
cmake --build build-u2022 --target sd-sim vela_example_runner
ctest --test-dir build-u2022 --output-on-failure --no-tests=error -L '^reference-u2022$'
```

Each run writes its configs, curves, logs and `result.json` to a fresh directory
under the build's `reference-u2022-reports/` directory.

### SDS numerical case labels

The PN2D, BVMethods and U-2022.12 registrations covered by the SDS
classification receive one device label when their CMake options are enabled.
The groups are PN2D (`sds-device-pn2d`), MOS / Gate (`sds-device-mos`), Schottky
(`sds-device-schottky`), and BJT (`sds-device-bjt`).

Preview the selected tests in an already configured build. CTest adds the
fixture setup required by the selected numerical tests.

```powershell
ctest --test-dir build-release/sentaurus2022 -N -L "^sds-device-pn2d$"
ctest --test-dir build-release/sentaurus2022 -N -L "^sds-device-bjt$"
```

The [desktop catalog](../../docs/vela_workbench.md#packaged-cases-and-ctest)
lists the packaged inputs. The BJT label also selects the source-only
BJT M0 regression. Select the two SLOT LDMOS tests with `slot-ldmos`.

### Sample linear systems

Use trusted local CTest recordings with their original bound inputs. Run
the baseline and state comparisons above first. Both build directories must
contain the sampling option. For an older revision, build it with the same
sampler instrumentation. Use the solver libraries and constants profile of
the recording. The state digest requires h5py. Each output directory must
be new.

```bash
python scripts/audit_sdevice_matrices.py "$before" "$before_build" build/matrices-before
python scripts/audit_sdevice_matrices.py "$after" "$after_build" build/matrices-after \
  --reference build/matrices-before/summary.json
```

Each command replays the final recorded deck in a temporary directory,
restoring its initial state, backend and recorded runtime settings. The
runner option `--sample-linear-system NEW_DIRECTORY MIN_ROWS` stops after
the first successful eligible solve. If invoking it directly, use a private
copy of the deck and its inputs because the stage may open outputs.
The response has `stage_completed=false`. A sample cannot establish
convergence or stand in for the physical Jacobian at the final bias.

For a Newton sweep, the minimum row count is the mesh node count plus one
to exclude scalar initialization. Equilibrium and Poisson-only stages can
sample the first scalar solve. The sample records the solver input at
dispatch, including any upstream scaling or constraint elimination. Backend
internal transformations may follow. An extended stage can still use a
binary64 matrix. Inspect `mantissa_bits` separately from stage precision.

Each directory holds `matrix.mtx`, `vectors.csv` (RHS and solution), and
`sample.json`. The verifier reads decimal values with 50 significant digits,
rejects invalid sparse structure and nonfinite data, and computes
`||Ax-b||inf / (||A||inf ||x||inf + ||b||inf)`. The default bound is
`1e-10`. It applies only to this diagnostic. Reference comparison also
requires matching command sets, effective decks, input digests, backend,
precision, matrix and vector hashes. A missing sample or failed comparison
returns a nonzero status and is listed in `summary.json`.

### Replaying audited matrices

The sample reports the input and returned direction width in `mantissa_bits`.
`backend_mantissa_bits` describes the factorization scalar. A `promoted`
SparseLU solve accepts a binary64 system, solves in wider arithmetic and
rounds the direction once on return. A `native` extended sample retains its
wide input and direction. Old samples without these two additional metadata
fields can still be inspected.

To compare fixed inputs after the audit above, build the optional executable
and use a fresh output directory. Substitute your build and audit paths.

```bash
cmake --build build --target linear_solver_replay
build/linear_solver_replay sparselu build/one.json --sample build/matrices/sample-000
python scripts/replay_sdevice_matrices.py build/matrices build/linear_solver_replay build/replayed --backend sparselu --backend umfpack
```

Each batch checks the recorded matrix and vector digests, then requires the
original backend to reproduce the direction exactly on the same build and
runtime configuration. Each additional backend runs on binary64 inputs only.
Native extended samples use `extended_sparselu` at the recorded width.
Select backends available on the machine. An unavailable backend fails its
case. The batch restores the numerical thread controls from new audit
summaries. Supply the matching vendor libraries locally. For older
summaries, also restore the original thread controls before launching.
No block layout is inferred from the row count. The `keep_psi` variants
require layout information absent from these samples.

The executable solves for both `b` and `2b`, checks linearity and applies
the `1e-10` normwise gate in solver coordinates. The report records the
direction difference, absolute residual, and the largest row-wise error
`|Ax-b|_i / (|A| |x| + |b|)_i` with a one-based row number. A zero
denominator contributes zero. Interpret this diagnostic alongside the
absolute residual, especially for tiny row scales. Different backends can
have different directions on ill-conditioned systems. Validate terminal
currents and spatial fields separately with the device regression.

## Density-gradient field output

With `VELA_ENABLE_TRANSPORTMODELS_DG_IDVD_CI=ON`, run
`ctest --test-dir build -R '^sdevice_quantum_plot$' --no-tests=error --output-on-failure`.
This uses the pinned TransportModels pp13 inputs in a private directory, PARDISO MKL
and monolithic density-gradient coupling. It checks the explicit VTU fields,
quantum correction unit and signed values against the accepted HDF5 state.
Without h5py the comparison is skipped (77).

## Terminal and input renaming

The enabled BJT M0, BJT current boundary, TransportModels IdVd and TrenchGate
IGBT IV/BV reference suites register matching `sdevice_rename_*` tests. Run
`ctest --test-dir build -L '^rename-check$' --no-tests=error --output-on-failure`
to compare original and renamed plans. Each run checks its own normalized CMD
digest before comparing contact names, solver controls and sweep settings.

For numerical pairs, omit `--check` and use the matching reference backend.
On Linux with oneMKL configured, examples from the checkout root are

```bash
VELA_LINEAR_SOLVER=pardiso_mkl python tests/regression/check_sdevice_renaming.py --launcher build/sd-sim --case bjtcurrentbc
VELA_LINEAR_SOLVER=umfpack python tests/regression/check_sdevice_renaming.py --launcher build/sd-sim --case igbt_iv
```

Other choices are `bjt_m0`, `transportmodels_idvd` and `igbt_bv`. The numerical
check compares accepted biases, iterations, per-terminal electron, hole and
total currents, endpoints, and final nodal arrays. The IGBT pair also renames
the active silicon region. Use the orchestrator nonlinear junction test for
the regional PN case.

For STI with the prepared finite-metal input directory and h5py, run
`python tests/regression/check_sti_contact_roles.py --launcher build/sd-sim --inputs <inputs>`.
It changes only a private copy, tests stale grid rejection and checks the
rebound finite-metal deck without a breakdown sweep. Add `--short` for two
2 V runs or `--full` for the original and renamed breakdown sweeps. The full
test preserves the native current bracket, 0.1% BV gate, load-line tolerance
and first-crossing snapshot checks in [sti_ldmos_bv.py](sti_ldmos_bv.py).

For SLOT use [check_slot_contact_roles.py](check_slot_contact_roles.py) with
`--launcher build/sd-sim --inputs <inputs> --case idvd` or `--case idsat`.
The input directory contains `run.cmd`, `idsat.cmd`, `defaults.par`, the
parameter files and `mesh/slot_msh.{grd,dat}`. Use `--check` for the original
plans, `--full` for the original ramps, or neither for the 0.01 V smoke test.
The renamed case deliberately gives a silicon contact the old gate name.

To register all eight numerical pairs in a configured Linux reference build,
enable the corresponding real-device suites and supply both private directories.
The two external groups can also be enabled independently. Solves default to off.

```bash
cmake -S . -B build -DVELA_ENABLE_SDEVICE_RENAME_SOLVES=ON \
  -DVELA_ENABLE_REFERENCE_U2022_CI=ON -DVELA_ENABLE_BJTCURRENTBC_CI=ON \
  -DVELA_ENABLE_TRANSPORTMODELS_IDVD_CI=ON -DVELA_ENABLE_TRENCHGATE_IGBT_CI=ON \
  -DVELA_RENAME_SLOT_INPUT_DIR=/path/to/slot -DVELA_RENAME_STI_INPUT_DIR=/path/to/sti
cmake --build build --target sd-sim
ctest --test-dir build -N -L '^rename-'
ctest --test-dir build -L '^rename-check$' --no-tests=error --output-on-failure
ctest --test-dir build -L '^rename-solve$' --no-tests=error --output-on-failure --output-junit rename.xml
```

A complete registration has eight plan checks and eight solves. Check the
inventory when enabling only a subset. Use the U-2022.12 constants and MKL
runtime for the reference suites, UMFPACK for IGBT when available and the
fixed extended80 profiles for SLOT and STI. Use local temporary storage for
long solves. Each successful solve prints `RENAME_RESULT=` with per-stage
accepted point counts, field count and the largest absolute sum of terminal
total currents in A/um. The sum is diagnostic. Both traces must agree exactly
after reverse mapping, including the printed per-terminal currents from which
the sum is computed. This does not set a new absolute KCL tolerance.

## SLOT LDMOS device regressions

The [SLOT DF-ISE fixture](../../reference_tcad/slot_ldmos_sentaurus2022/ci_u2022_12/README.md)
provides the four case inputs with a shared GRD/DAT mesh. Load its CMake
cache initializer to enable all four existing tests on a fresh build.

For a targeted contact-role regression, run both commands from the repository
root after building the extended80 launcher and runners with that fixture.

```bash
python tests/regression/check_slot_contact_roles.py --case idvd --launcher build-slot/sd-sim --inputs build-slot/slot-ldmos-fixture-v1/inputs
python tests/regression/check_slot_contact_roles.py --case idsat --launcher build-slot/sd-sim --inputs build-slot/slot-ldmos-fixture-v1/inputs
```

The test makes private copies, shortens each ramp to 0.01 V and compares
the original and renamed electrodes on the 13,881-node mesh. It checks
the model, gate prebias, terminal currents, iterations and final fields.
Pass `--baseline-launcher` with a compatible reference build to check
both runs against an earlier revision. Pass `--full` to preserve both original ramps
and check the final gate and drain voltages in each run. The independent
reference gates remain in the CTest cases below.

Configure with `VELA_ENABLE_SLOT_LDMOS_CI=ON` to register
`slot_ldmos_bvds_sdevice`, `slot_ldmos_idvg_sdevice` and
`slot_ldmos_idvd_sdevice`. The option defaults to `OFF`. Set
`VELA_SLOT_LDMOS_BVDS_CMD`, `VELA_SLOT_LDMOS_IDVG_CMD` and
`VELA_SLOT_LDMOS_IDVD_CMD` to preprocessed original CMD files in
self-contained input directories when using external fixtures. Include the TDR or GRD/DAT mesh and
doping data and PAR files. Use paths relative to the CMD for deck inputs
and outputs.

For the qualified BVDS and IdVg IALMob runs, set the following cache entries
for each prefix `VELA_SLOT_LDMOS_BVDS` and `VELA_SLOT_LDMOS_IDVG`:

| Suffix | Value |
| --- | --- |
| `_REFERENCE_DECK` | Path to the qualified Vela reference deck |
| `_DFISE_GRID` | Path to the matching DF-ISE export of the native grid |
| `_PARAMETER_SHA256` | SHA-256 of the native PAR referenced by the CMD |
| `_POLY_PARAMETERS` and `_POLY_SHA256` | Path and SHA-256 of the poly-Si PAR, when required |
| `_LOAD_STATES` | A CMake list of alternating `Load` prefixes and Vela HDF5 states, when required |

If the IdVd package uses an explicit material defaults library, set
`VELA_SLOT_LDMOS_IDVD_DEFAULT_PAR`.

IDSAT has a separate switch, `VELA_ENABLE_SLOT_LDMOS_IDSAT_CI`, which also
defaults to `OFF`. Enable it to register `slot_ldmos_idsat_sdevice` and pass
the prepared original CMD as `VELA_SLOT_LDMOS_IDSAT_CMD`. If the package
uses a separate defaults library, set `VELA_SLOT_LDMOS_IDSAT_DEFAULT_PAR`.
The three other SLOT CMD packages are optional when enabling IDSAT alone.

```bash
cmake -S . -B build-release \
  -DVELA_ENABLE_SLOT_LDMOS_IDSAT_CI=ON \
  -DVELA_SLOT_LDMOS_IDSAT_CMD=/path/to/idsat/IDSAT_des.cmd \
  -DVELA_SLOT_LDMOS_IDSAT_DEFAULT_PAR=/path/to/idsat/defaults.par
cmake --build build-release --target sd-sim
ctest --test-dir build-release -R '^slot_ldmos_idsat_sdevice$' --output-on-failure
```

Build `sd-sim` and its runtime targets, then run `ctest -L slot-ldmos --output-on-failure`.
The runner uses the build's `sd-sim` by default. `VELA_SLOT_LDMOS_SD_SIM`
can explicitly select a separately qualified SLOT-capable runtime with its
companion tools and scripts. The tests require successful `sd-sim`
execution and verify potential and density unknowns with UnitScaling in
every emitted stage. With `Math { ExtendedPrecision }`, each stage must
report end-to-end float80 and produce a verified accepted-state archive.
The tests check the CMD voltage endpoint or the BVDS current stop, as well
as the current curve, final VTU and run log. IdVd must first complete the
gate sweep at zero drain bias before sweeping the drain. IDSAT checks both
voltage endpoints and verifies that the drain endpoint at zero gate bias
is saved and reloaded before sweeping the gate at fixed drain bias. For
extended80 IDSAT inputs, the regression checks the accepted HDF5 restart
archive hashes and the exact voltage and current controls across the Load
stage. Vela's `sentaurus_import` also reads the final TDR back and compares
potential and carrier densities by region with the Float64 VTU for the
same accepted bias. IDSAT exports HDF5 v16 by default. Configure
`-DVELA_SLOT_LDMOS_IDSAT_TDR_FORMAT=ogawa` to run the same regression with
Ogawa v17 on an Ogawa-enabled build. This check uses Vela executables and
does not require any Sentaurus software. Each test keeps its run directory
and logs under `slot-ldmos-reports/` in the build tree.

## STI LDMOS off-state BV

These tests are disabled by default. The [STI LDMOS fixture](../../reference_tcad/sti_ldmos_sentaurus2022/ci_u2022_12/README.md)
includes the pp2574 BV sweep and the six-terminal 150 V input check.
Run from the checkout root with HDF5 import, the extended80 runner and the
matching MSYS2 Python environment.

```powershell
cmake --preset windows-ucrt64-release -C reference_tcad/sti_ldmos_sentaurus2022/ci_u2022_12/EnableStiFixtures.cmake
cmake --build --preset windows-ucrt64-release --target sd-sim
ctest --preset windows-ucrt64-release -L "^sti_ldmos_bv$" --no-tests=error --output-on-failure
```

The initializer verifies the archive SHA-256, extracts the inputs into
`build-release/sti-ldmos-fixture-v1/inputs` and selects them even if the build
previously used an external directory. To use external inputs, replace the
`-C` argument and its path with `-DVELA_ENABLE_STI_LDMOS_BV_CI=ON` and
`-DVELA_STI_LDMOS_BV_INPUT_DIR=D:/path/to/fixtures`.

The [runner](sti_ldmos_bv.py) uses the built `sd-sim` launcher in a new
subdirectory of `build-release/sti_ldmos_bv` for each test. It records hashes
in `inputs.json`, logs in `sd-sim.log`, and sweep statistics in `summary.json`.
The final HDF5 TDR contains fields on the semiconductor/dielectric
partition. Its ordered vertices and regional triangles are checked against the
accepted VTU. Finite metal drops and branch current diagnostics remain in
`stage01.csv.metal.jsonl` and the restart retains the metal state.

The primary tests require the following files together.

- Original `pp2574_des.cmd` and `pp2574_des.par`, plus the HDF5 grid
  `n2273_fps.tdr` matching the sidecar digest.
- `pp2574_des.vela.json`, `ialmob_transport.json`, `ialmob_clipped_candidate.json`,
  `transport_couples.csv` and `metal.json` from the same mesh qualification.

`sti_ldmos_bv_input` checks the binding, reported donors/acceptors, finite
metal, IALMob, unit-scaled potential and carrier densities, and extended80.
`sti_ldmos_bv_short` changes only a private copy to stop at 2 V external,
preserving the 20 mV initial step and 2 mV minimum. The full sweep retains
the original 200 kV target, growth factor 1.5, decrement 2 and series
resistance of 1e12 ohm um. CTest fixtures require input and short checks
before the full solve. A failure leaves the work directory for diagnosis.

`sti_ldmos_bv_full` brackets the first absolute drain current of 1e-7 A/um
and interpolates **inner** drain voltage linearly in current. The Sentaurus
reference is 151.573 V. The proposed regression tolerance is 0.1% (0.152 V),
covering the observed 0.096 V difference of the qualified Vela baseline.
The test also checks the 1e-7 V load residual and the first accepted state
crossing each of 40, 60, 90 and 120 V without forcing extra steps. The
Newton count includes rejected attempts. Counts are diagnostic.
`AvalFlatElementExclusion=1.5` is recorded as W102 and has no effect on this
Vela baseline. The regression does not establish agreement for that option.

`sti_ldmos_bv_reference` separately checks the six-terminal direct-bias
`STI_LDMOS_reference_150V.cmd` with `STI_LDMOS.tdr`, `metals.json`,
`sti_150v_extended.vela.json`, `datexcodes.txt` and
`u2022_12_silicon_selection.diagnostic.par`. The source CMD has no
Parameter declaration. The test inserts one into a private copy, uses the
equipotential metal projection, and verifies all 12 stage goals through
150 V with `--check`. It does not measure the series-resistor BV.

## Isothermal device sweeps

Configure with `-DVELA_ENABLE_ISOTHERMAL_CI=ON`, SuiteSparse UMFPACK and
`-DVELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12`. Build `sd-sim` and
`test_recombination`. Run `ctest --test-dir <build> -R '^isothermal_.*_sdevice$' --no-tests=error --output-on-failure`
and `<build>/test_recombination '[isothermal]'`.

The [driver](isothermal_devices.py) creates a fresh input for every
temperature (250, 300, 350 and 400 K). It checks the two-region silicon
PN junction at 0.2 V, the BJTcurrentBC grid with reported doping at
0.4 V base bias, and the SimpleMOS n17 grid at 0.05 V drain bias.
These are short generic transport sweeps. They check temperature binding,
regional overrides, bias completion and finite, temperature-sensitive
terminal currents. The absolute sum of terminal currents at the final
bias must be at most 1% of the largest absolute terminal current.
The MOS case uses 1 V gate bias and the fixture's population and
interface discretization with constant mobility and SRH only.
PN covers Auger, BJT covers Fermi statistics and OldSlotboom.
All three tests check Unit potential and density coordinates in each
coupled deck. PN and BJT use compensated population Newton. For their
voltage ramps every accepted point must satisfy the enforced local
carrier-row and global continuity checks. BJT uses the effective-potential
Fermi SG formulation required by this operator. The MOS fixture keeps its
own population stopping policy. Its terminal balance check alone does
not certify local continuity. The 300 K runs also capture the final device
system. The PN test checks that a zero-bias checkpoint is rejected at the
end of the forward sweep. Agreement with external curves at other
temperatures is outside these tests. See `isothermal-reports` for the
emitted CMD files, logs and current summaries in A/um.

With `VELA_ENABLE_ISOTHERMAL_CI=ON`, run
`ctest --test-dir <build> -j2 -R '^isothermal_(pn|bjt|mos)_phumob$' --no-tests=error --output-on-failure`
for three 300 K compensated controls. They share the SimpleMOS silicon
parameter file and deliberately omit the regional constant mobility
overrides of the temperature sweep. PN uses bulk PhuMob with SRH and
Auger. BJT uses bulk PhuMob with effective-potential Fermi SG. MOS uses
PhuMob and Lombardi without high-field saturation. Each test checks the
emitted model, Unit density coordinates, enforced carrier rows and global
closure through initialization and bias steps, terminal balance and the
bound final HDF5 checkpoint. The final PLT currents must match the
checkpoint-bound CSV at every terminal, with positive current at the
forward-biased sweep contact. Absolute closure can apply at small source
magnitudes. Both carriers must qualify for relative closure at the final
bias. These tests establish internal consistency at the selected biases.
Use the separate SimpleMOS low-current control for the high-field model.
Keep compensation opt-in when comparing decks, since changing the stopping
policy can change accepted bias steps and the available model combinations.

Run `ctest --test-dir <build> -R '^isothermal_pn_compensated_mesh_sweep$' --no-tests=error --output-on-failure`
for the additional standard-tier PN check. It uses the same two-region
junction at 300 K with 20, 40, 80, 160 and 320 lateral intervals and
separate ramps to -0.2, 0.01 and 0.2 V. Each run checks the mesh dimensions,
compensated convergence and terminal balance. The final currents must have
the expected polarity and ordering. At each bias the current difference
between the two finest meshes must be smaller than between the two coarsest.
This checks a refinement trend without assuming monotone convergence or
establishing a continuum reference. See `isothermal-pn-mesh/pn_mesh_sweep.json`
for the currents in A/um and terminal imbalance.

### Frozen density systems

Use a completed single-voltage stage and its unmodified mesh, material,
doping, CSV and HDF5 files. Keep one directory per run. For example, from
the project root run

```sh
python scripts/validation/capture_density_baseline.py --runner build/vela_example_runner --deck path/to/trial_vela/simulation_stage01.json --output build/frozen-pn
```

The capture tool reads the last converged point, uses the inner voltage
for a load line and reassembles the device without an external circuit or
a Newton update. The runner checks the original stage and its input files
against checkpoint metadata and requires matching contact biases. The
density checkpoint records a SHA-256 digest of the CSV header, final row
and row count. Regenerate older checkpoints for this audit. The digest
binds the reported endpoint, without certifying intermediate row values.
Normal restart semantics are unchanged. The
tool checks the three nodal blocks in `system/physical.mtx`
and `system/vectors.csv`. The CSV uses zero-based row indices and repeats
the nodal potential (V) and densities (m^-3) for each block. Matrix Market
indices start at one. The RHS is -F. For compensated states, `packed`
and `state_low` hold the high and low parts in internal units. Multiply a
direction by `column_scale` to obtain physical potential and internal
density increments. Prescribed rows are identities. The tangent precedes
row equilibration. Compensated captures require avalanche to be disabled.
Ordinary population captures use the packed device coordinates. The summary records input and output hashes and terminal
currents (A/um).

For native comparisons match the mesh, active rows, terminal biases,
units, column scales, residual signs and Newton iteration. A pre-update
Jacobian belongs with its pre-update RHS. A comparison to an accepted
state on a different set of degrees of freedom must identify the common
rows and retain any circuit unknown separately.

### BVMethods pp5 matrix comparison

[compare_bvmethods_density.py](../../scripts/validation/compare_bvmethods_density.py)
compares the 300 K U-2022.12 pp5 debug export and Vela Unit, double
precision, uncompensated density assembly with continuity row scaling off.
Run it once per Newton iteration from the project root, for example

```sh
python scripts/validation/compare_bvmethods_density.py build/native/ten_mV_11 build/replay/system build/check-11 --terms build/replay/terms.csv
```

Use the **pre-update** device state and inner voltage for the Vela probe.
At fixed bias use the previous undamped update's TDR only after checking
its fields against the next VAR values. A final accepted checkpoint can
be a different state. Keep the HDF5 seed separate from accepted states.
Use the same device mesh and original node IDs throughout.

- Supply a reduced Matrix Market file and CSV with the same stem. The
  CSV requires one-based `row`, native `block`, zero-based `node`,
  `var_before`, `rhs_before` (RHS1) and `direction` (SOL). Preserve
  the same order in both axes. Blocks 0, 2 and 3 represent potential,
  electrons and holes. Collapse the 11 identical circuit aliases to
  block 1, node -1, verifying duplicate entries before retaining one.
- The Vela directory contains `physical.mtx` and `vectors.csv` from
  `frozen_population`. Optionally supply the CSV from
  `newton_carrier_term_probe` with `solved_equation_terms` enabled for
  exactly the same state. The reported relative mismatch uses the larger
  magnitude of contact flux and integrated source. It is a diagnostic
  without the solver's absolute floor or acceptance decision.
- The tool verifies the native linear equation before restricting to
  the common 6842 device coordinates at fixed contact voltage. It uses
  the union of nonzero positions, including one-sided entries. Inspect
  `entries.csv`, `rhs.csv` and `summary.json` in a new output folder.
  Relative L1 uses the converted native block norm. For near-zero RHS
  inspect absolute differences. A successful comparison means valid
  inputs and completed analysis, with no numerical equivalence implied.

Keep `system/binding.json` with the exported matrix and vectors. For
`--terms` and `--drain-probe`, keep each runner JSON, single-result log and
CSV together with the same stem. Start from the system probe configuration
and change only the probe type, terminal selector and output options.
The comparison verifies the exact files and matching state, mesh, physical
inputs and configuration fingerprints. These checks detect accidental
file substitutions and assume trusted producer logs and manifests.

With a matching drain `terminal_current_adjoint_probe` JSON, output log and
CSV sharing the same stem, add `--drain-probe build/replay/adjoint --outer-V 0.01`
for the 10 mV load point. Use the applied **outer** voltage from the native
deck. The pp5 circuit row gives the pre-update drain current in A/um as
`(Vouter - VT * var_before) / R - q * CN * 1e-4 * RHS1` with R = 1e7 ohm um.
The diagonal must match the load derivative. The check compares the drain
gradient on the common device columns in `drain.csv`. Supply artifacts from
one checkpoint only. The inner voltage check alone cannot identify the iteration.

### Low-current density diagnostic

`simplemos_density_current_audit` runs the 50 and 150 mV endpoints of the SimpleMOS
gate ramp at Vd = 50 mV. It uses the MOS reference CI configuration and
the original n17 mesh, models and drain ramp. The full raw curve test remains
separate. To inspect another accepted classical double-precision SG or Tri3
voltage sweep using uncompensated Unit density coordinates, run

```sh
python scripts/validation/audit_density_current.py --runner build/vela_example_runner --deck build/replay/simulation_stage02.json --output build/current-audit --contact drain --contact source --contact substrate
```

Use a new directory. This captures a frozen system, exports solved carrier
terms and oriented edges, and checks signed and absolute row sums.
On the legacy SG path this check covers the active continuity rows, since
Dirichlet conditions replace the other rows. On the BVMethods Tri3 path
the probe retains the unconstrained transport terms at contacts.
For each conducting contact it verifies `J^T lambda = grad I` against the
exported matrix. The historical scaled derivative column names phin and phip
denote the packed density variables here. `audit.json` distinguishes the
raw table current, the operator current, and the first-order estimate
`I_operator + lambda^T RHS`, where RHS = -F. The estimate changes neither
the state nor its convergence status. For SimpleMOS, inspect
`low_current.json` at 50 and 150 mV gate bias. Both points report the
raw, operator and estimated currents, signed relative errors and polarity,
plus solver acceptance, local row violations and global closure.
A known local or global failure sets `continuity_passed` to false.
A pass requires a measured zero violation count and qualified closure
for both carriers. Otherwise the status is null. The 2% local test applies
only to the 50 mV estimate. Both points check the sum over conducting
contacts. A passing estimate cannot qualify the raw sign or continuity.

With `VELA_ENABLE_MOS_REFERENCE_CI=ON`, `simplemos_idvg_sdevice` also
runs the full gate sweep using compensated density Newton. For a direct run
use `python scripts/run_mos_sdevice_ci.py simplemos --launcher build/sd-sim --full-bias-runner build/vela_example_runner --output build/mos-check`.
The original comparison and the compensated replay share the n17 mesh,
silicon parameters, 0.05 V drain bias and 51 archived gate targets from
0 to 2.5 V. The replay starts from initialization and checks every accepted
step against the same stage-specific continuity criteria as the low-current
control below. The replay checks the fixed electrode biases, stage-to-stage
checkpoint chain, Unit density coordinates and high-field PhuMob/Lombardi
model. Each target must match exactly one accepted bias within 1e-11 V. Every gate step must have positive drain current and a
terminal imbalance at most one millionth of the drain current. Targets must
occur in order without interpolation. Both curves retain the existing 2%
limits on maximum full-scale error and relative endpoint error. Inspect
`compensated_curve.json` for the signed relative error at each target,
including weak inversion where the full-scale metric can hide differences.
The replay changes stopping rules and can change the number of accepted
steps. It does not change the default solver or the native reference.

The SimpleMOS `--compensated-control` replays the generated initialization,
drain and gate decks in a clean directory with full compensated density
Newton. Initialization and both ramps enforce their own original local and
global tolerances. The initialization keeps its small-source rows. The
`trajectory` lists the accepted points by stage. At zero drain and gate
bias both carriers must pass absolute closure below the source floor.
This leaves relative closure unqualified. All driven points, including
zero gate voltage at a nonzero drain bias, require relative closure.
The frozen endpoint must match the terminal row and checkpoint. Insulator
carrier slots require zero state, tail, scale and RHS with an identity row.
The raw drain must have the reference polarity. Each conducting contact must
match the ordinary-state linear response within one millionth of the
reference drain magnitude, with the same budget on the signed sum. This
checks the response independently of the reference table's low-current
precision. The endpoint report keeps the signed error against that table.

To assess an ordinary Unit potential-density stage offline, enable both
`carrier_row_convergence` and `global_continuity_closure` in report or
enforce mode. Preserve the output CSV alongside its generated deck.

```bash
python scripts/validation/assess_density_replay.py path/to/simulation_stage02.json
```

The CSV must follow one monotone voltage ramp on the specified contact,
including both endpoints. For a fixed bias, supply one point.
The tool flags a replay on the first failed local or global check and
counts all failures. A pass below the source floor is recorded separately
and does not demonstrate relative closure. A flag is evidence for trying
a supported compensated run from initialization. The tool never modifies
a checkpoint or replaces ordinary results. A clean stage says nothing
about other stages, model support or current accuracy against a reference.

The runner accepts a new path in `density_flux_output_csv` for a density
`newton_carrier_term_probe`. The legacy SG path emits one contribution per mesh edge
and carrier with a blank cell field. The BVMethods path emits one
contribution per triangle edge and carrier. Add the value to node0 and subtract it from node1.
`flux` uses continuity-row units. `flux_A_per_um` includes the positive
charge and length conversion, with the particle-flux sign for both carriers.
The terminal conventional current uses hole minus electron contributions.
For an independent edge comparison supply `--edge-reference path/to/reference.csv`
with columns `node0,node1,carrier,flux_A_per_um`, original node IDs,
`electron` or `hole`, and the same state, units and sign convention.
Use an optional `cell` column for separate triangle contributions. Supply
one record per carrier and undirected edge in mesh mode, or per carrier,
edge and distinct cell in triangle mode. The audit checks ampere conversion
before summing and compares contact cuts to the terminal operator.
The tool normalizes orientation, sums adjacent cell contributions and
requires identical support including zero edges. Nodal RHS and current
vectors alone cannot determine a unique set of directed edge fluxes.

### Low-current response and convergence controls

Use a build with HDF5 state support, UMFPACK and the
`sentaurus_u2022_12` constants profile. The optional `--verify-primal`
flag requires NumPy and SciPy in the regression Python environment.
Without the flag the audit only needs the standard library.

```sh
python tests/regression/isothermal_devices.py pn --launcher build/sd-sim --output build/pn-check --current-response --verify-primal
python tests/regression/isothermal_devices.py bjt --launcher build/sd-sim --output build/bjt-check --current-response --verify-primal
python scripts/run_mos_sdevice_ci.py simplemos --launcher build/sd-sim --low-current-runner build/vela_example_runner --output build/mos-check --compensated-control --writeback-control --verify-primal
```

The PN and BJT commands first run the strict compensated SDevice controls
at 250, 300, 350 and 400 K. They replay the generated stages from scratch
in ordinary density coordinates with the physical checks in report mode.
This isolates the numerical experiment from the original configuration.
Each nonzero terminal estimate must match the compensated endpoint to
relative 1e-8. Inspect `pn_response.json` or `bjt_response.json` for
individual currents, row violations and closure status. This test compares
two Vela numerical paths on identical inputs. It is not an independent
simulator reference.

The SimpleMOS control starts at the same drain checkpoint and changes
only `population_writeback` to `boltzmann_psi_compensated` for the gate
ramp. It checks raw drain polarity at 50 and 150 mV and tests each
first-order estimate for stability to relative 1e-8 across writeback
choices. Inspect `low_current.json` and the `writeback/frozen` folders.
The production defaults and the original reference thresholds are unchanged.

With `--verify-primal`, the audit solves `J dx = RHS` once using
row and column equilibration and SuperLU. In original coordinates it checks
the maximum componentwise backward error
`abs(J dx - RHS) / (abs(J) abs(dx) + abs(RHS))`, with zero for an exact
zero row residual at zero scale. It independently evaluates
`I_operator + grad(I) dot dx` for each terminal. The backward error and
the gap to the adjoint estimate (relative to the larger magnitude) must
each be below 1e-8, consistent with the existing transpose solve check.
The two estimates share a linearization. Agreement tests the algebra only.
It cannot establish nonlinear convergence or authorize a change to the
raw terminal current.
