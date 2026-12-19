# Architecture

Vela is a C++20 CMake project centered on the `vela_core` static library.
`vela_example_runner` is the command-line executable used by JSON simulation
decks and reference-case workflows. Optional pybind11 bindings expose a thin Python API when
`VELA_ENABLE_PYTHON=ON`.

## Source Layout

| Area | Paths | Responsibility |
| --- | --- | --- |
| Core | `include/vela/core`, `src/core` | Scalar types, constants, SI scaling helpers, and `unit_scaling` input conversion. |
| Mesh | `include/vela/mesh`, `src/mesh` | Mesh entities, JSON mesh topology, edge construction, and box/control-volume geometry. |
| Material | `include/vela/material`, `src/material` | Built-in Si/SiO2 parameters and optional material override loading. |
| Boundary | `include/vela/boundary`, `src/boundary` | Contact and explicit Poisson boundary type parsing. |
| Physics | `include/vela/physics`, `src/physics` | Doping, carrier statistics, mobility, recombination, impact ionization, and bandgap narrowing. |
| Discretization | `include/vela/discretization`, `src/discretization` | Bernoulli and Scharfetter-Gummel flux kernels. |
| Equation | `include/vela/equation`, `src/equation` | Poisson, drift-diffusion, and coupled-DD assembly. |
| Numerics | `include/vela/numerics`, `src/numerics` | Residual norms and line search. |
| Solver | `include/vela/solver`, `src/solver` | Linear solve, Gummel iteration, coupled Newton solve, and solution validation. |
| Simulation | `include/vela/simulation`, `src/simulation` | Config parsing, Poisson driver, curve sweep helpers, and adaptive DC sweep orchestration. |
| Post | `include/vela/post`, `src/post` | Contact current, electric field, terminal charge, and stored charge diagnostics. |
| IO | `include/vela/io`, `src/io` | Mesh reading plus CSV/VTK output. |
| Tools | `src/tools` | `vela_example_runner` CLI. |
| Python | `bindings`, `python/vela` | Optional pybind11 wrapper and small Python helpers. |

## SDevice section boundaries

The [deck emitter](../scripts/vela_sdevice/deck_emit/__init__.py) coordinates
the validated execution IR, the materials report, mesh qualification and
profile overrides. It writes a solver configuration for each stage. The
following boundaries apply to the supported command subset.

| Section | Translation | Runtime responsibility |
| --- | --- | --- |
| Physics | [physics.py](../scripts/vela_sdevice/deck_emit/physics.py) maps effective models, material parameters and interface transport. | Carrier statistics, mobility, local recombination and impact ionization use the physical state at the current trial point. |
| Math | [math_controls.py](../scripts/vela_sdevice/deck_emit/math_controls.py) applies precision, records numerical choices, and translates stopping criteria and avalanche derivative controls. | The solver controls convergence and matrix solution. Avalanche source evaluation and its Jacobian can be selected separately. |
| Solve | [solve.py](../scripts/vela_sdevice/deck_emit/solve.py) groups initialization stages and converts normalized sweep steps and checkpoints to physical values. | The emitter chains the stages. The orchestrator runs them and propagates the accepted bias and state. |

Shared [strategies](../scripts/vela_sdevice/deck_emit/strategies.py) still
qualify combinations of sections. The emitter retains the order of profile
and sidecar overrides, Save/Load handling and stage-specific solver dispatch.

### Adding a device with existing models

Use `sd-sim --check device.cmd` to inspect the emitted stage plan, the
`simulation_stage*.json` files and the model decisions before running a
new CMD. Supply the same material library, grid, numerical options and
profile that will be used in the solve. Check-only emission validates inputs
and translates the equations. It cannot establish convergence or check the
final bias reached after a sweep.

For a fixed set of inputs and controls, renaming the CMD may change paths
and provenance. It should preserve the numerical decks. The [deck emission
tests](../tests/regression/test_sdevice_deck_emit.py) exercise this invariant.
When extending [strategy selection](../scripts/vela_sdevice/deck_emit/strategies.py),
base eligibility on the contacts, materials, physics, mesh and solve stages.

The explicit `--two-terminal-population` option selects density coordinates
and update controls for a silicon voltage problem with two ohmic contacts.
The roles follow the CMD and grid, including the electrode selected by each
Goal. The [Math policy](../scripts/vela_sdevice/deck_emit/math_controls.py)
resolves mixed precision before mesh import and again during standalone deck
emission. The two-terminal selector requires double precision unless the user
explicitly requests the compensated mixed path with `--allow-mixed-extended80`.
The PN2D compatibility option retains its original contact names and precision policy. See [the configuration schema](config_schema.md)
for the selection limits. The optional `--population-linear-defect` is
applied after all stages have selected their operators. It cannot enable a
different coordinate system or override a conflicting configured method.

[Physics selection](../scripts/vela_sdevice/physics_selection.py) translates
the canonical CMD models into the active PAR families. It binds bulk
selectors to the imported silicon regions. The effective model union
selects PAR families. The optional regional table controls which sources
are active in each cell. [PAR resolution](../scripts/vela_sdevice/materials/parameters.py)
checks the value each region inherits and retains the source of every
regional override. Material evaluation still owns the temperature laws.
[Coefficient projection](../scripts/vela_sdevice/deck_emit/coefficients.py)
converts active inputs to solver units, separately from model activation,
SLOT population controls and the choice of spatial discretization.
[Regional projection](../scripts/vela_sdevice/deck_emit/regional.py) emits
a named table only when the supported silicon inputs differ. Newton's
`sourceConfig()` carries the same laws into assembly and sweep diagnostics.
[RegionalRecombination](../include/vela/equation/RegionalRecombination.h)
groups incident cell areas by region at each node. The residual and its
Jacobian combine rates and derivatives with identical fractions. The
[SG mobility helpers](../include/vela/equation/TransportMobility.h) select
the cell's constant or Masetti law for both the assembly cache and terminal
currents. For regional high-field transport the cache pairs each carrier's
low-field samples with their Canali parameters or an explicit inactive
entry. The flux and its quasi-Fermi derivative use the same ordering.
Regional lifetime parameters are resolved before node evaluation.
For [regional impact ionization](config_schema.md#regional-impact-ionization),
Newton configuration constructs immutable carrier laws. The
[avalanche geometry helpers](../include/vela/equation/AvalancheGeometry.h)
combine them on the same truncated edge support in source records,
finite-difference perturbations and fixed-state audits. Nodal coefficient
plots instead use the incident triangles' barycentric volume shares.
Regional path tracing reuses these SG records or evaluates the incident
cell law on continuous path segments. The [regional compatibility table](../configs/schema/regional-physics.json)
ships with the Python archive and is embedded into both native builds by CMake.
The emitter validates each final stage after strategy overrides. The native
reader checks resolved transport and ionization settings against the same
allowlists before constructing regional laws. Mesh, units and model-specific
invariants are still checked where their inputs are available.
For a scoped example and limits see the [configuration schema](config_schema.md#bulk-physics-and-regional-par-inputs).

[Transport controls](../scripts/vela_sdevice/transport_controls.py) check
ideal contacts, initialization and coupled equation sets. The
[bipolar path](../scripts/vela_sdevice/bipolar_transport.py) distinguishes
two voltage goals from a voltage-to-current transition followed by a
second voltage goal. The latter must hold the switched terminal. Both
the old profiles and the new options use the same numerical builders.

[MOS box transport](../scripts/vela_sdevice/box_transport.py) resolves the
equation sets, voltage goals and compensation request before constructing
the numerical controls. The imported mesh must confirm three Si terminals
and one polysilicon gate. The terminal-balance list follows CMD order.
Archived profiles share the same DD and density-gradient builders.
For calibrated Boltzmann DG, the explicit interface coefficients come from
the launch arguments. The [shared grouping rules](../scripts/vela_sdevice/transport_controls.py)
merge the initial solves. Save attaches to the preceding stage and Load
occupies a frozen stage excluded from the calibration.

[SLOT model selection](../scripts/vela_sdevice/slot_transport.py) resolves
the native Fermi/PhuMob path and the explicitly bound Boltzmann IALMob
path. It checks the avalanche Math pair against the reference operator.
[File binding](../scripts/vela_sdevice/orchestrator/slot_ialmob.py) verifies
topology, maps decimal coefficients, binds restart inputs and projects
materials. The report separates geometry, material and doping file digests.
Matching geometry alone gives no assurance of matching model parameters.

Explicit controls still matter. [Numerical profiles](../scripts/vela_sdevice/orchestrator/configuration.py)
can also change material or discretization settings. Bound SLOT IALMob inputs
require their qualified reference deck, grid and parameter identities.
Do not infer these choices from the CMD filename. Compare the [recorded
stages and states](../tests/regression/README.md#comparing-two-sdevice-frontends)
when migrating a profile into a more general decision rule.

## Coupled transport state

[TransportState](../src/equation/CoupledDDTransport.cpp) owns the carrier
densities, physical potentials, referenced increments and mobility driving
fields for one evaluation. Residual, continuity-term and SG edge diagnostics
use this preparation. An oriented edge keeps its node-0 reference and
transport drop separately. Edge workers read the prepared state. A trial
point or feedback substitution gets fresh fields. The Jacobian retains
worker-local perturbed endpoints and shares the avalanche field selection.
The edge diagnostic evaluates mobility directly for an independent check.

- [ElectronTransport](../include/vela/physics/ElectronTransport.h) applies the
  same quantum coupling to the electron density and its eta derivative.
  Terminal currents share its transport potential and retain their resolved
  potential drops.
- [RecombinationModel::localRate](../src/physics/RecombinationModel.cpp)
  evaluates SRH and Auger before volume weighting in assembly, sweep totals
  and contact continuity balance. A shifted SRH state or different SRH
  electron population prevents reuse for generalized Auger.
- `AvalancheFields` distinguishes nodal, direct edge, triangle and element
  sources. Nodal electric driving uses one field for both carriers unless
  separate quasi-Fermi gradients are requested. Edge-based models retain
  their source mapping, component diagnostics and derivative stencils.
  The residual requests coupled generation. Diagnostics can also request
  postprocessed generation.

## Assembly and sweep ownership

The coupled DD equations keep one public assembler and split the implementation
by the data each calculation needs. New models should start in physics and use
the existing assembly entry points.

| Scope | Owner |
| --- | --- |
| Material data for a fixed mesh, doping and temperature | [NodeBandData](../include/vela/equation/NodeBandData.h) supplies effective intrinsic density, separate electron and hole prefactors and density of states to DD, contact currents and sweep diagnostics. The sweep keeps the original BGN temperature conversion and diagnostic thermal voltage. |
| Local band-to-band generation | [BandToBandSource](../src/equation/BandToBandSource.cpp) converts units and integrates the model on semiconductor cells or transport nodes. Nonlocal tunneling has its own path integration. |
| Packed unknowns, quasi-Fermi references and density transforms | [CoupledDDState](../src/equation/CoupledDDState.cpp) |
| Prepared edge and cell coefficients | [CoupledDDKernels](../src/equation/CoupledDDKernels.cpp) |
| Residual and boundary rows | [CoupledDDAssembler](../src/equation/CoupledDDAssembler.cpp) |
| Source residuals and source derivatives | [CoupledDDSources](../src/equation/CoupledDDSources.cpp) |
| Sparse structure and numeric values | [CoupledDDJacobianPattern](../src/equation/CoupledDDJacobianPattern.cpp) owns the pattern and offsets. [CoupledDDJacobian](../src/equation/CoupledDDJacobian.cpp) fills the matrix. |
| Term and edge audits | [CoupledDDDiagnostics](../src/equation/CoupledDDDiagnostics.cpp) and [compensated population diagnostics](../src/equation/CoupledDDPopulationDiagnostics.cpp) |

[Parallel range dispatch](../src/equation/CoupledDDParallel.h) is shared across
the residual, Jacobian and population probes. The optional dispatch experiment
uses the same compile definition for these translation units.

[NewtonConfig](../src/solver/NewtonConfig.cpp) parses and validates controls.
[NewtonProblem](../src/solver/NewtonProblem.cpp) builds boundaries, initial
states and physical scales. Carrier-row recovery shares the scaling calculation
and keeps its original operator settings. [Sweep configuration](../src/simulation/DCSweepConfigParsing.cpp)
resolves contacts and continuation controls before stepping.
[Sweep diagnostics](../src/simulation/DCSweepDiagnostics.cpp) reuse the fixed
material data across accepted points. Trial-dependent fields are recomputed.

## Assembly helper dependencies

[AssemblerUtils.h](../include/vela/equation/AssemblerUtils.h) remains available
for compatibility. Production callers include the modules they use. For
example, Poisson needs charge and geometry, while Newton configuration only
needs the avalanche option checks.

| Operation | Entry points |
| --- | --- |
| Mesh adjacency, transport measures and charge rows | [FiniteVolumeGeometry](../include/vela/equation/FiniteVolumeGeometry.h), [ChargeAssembly](../include/vela/equation/ChargeAssembly.h), [InterfaceAssemblyConfig](../include/vela/equation/InterfaceAssemblyConfig.h) |
| Surface fields, carrier averaging and mobility | [InterfaceGeometry](../include/vela/equation/InterfaceGeometry.h), [SurfaceFields](../include/vela/equation/SurfaceFields.h), [TransportMobility](../include/vela/equation/TransportMobility.h) |
| Model selection, field reconstruction and source volumes | [AvalancheOptions](../include/vela/equation/AvalancheOptions.h), [DrivingFields](../include/vela/equation/DrivingFields.h), [AvalancheGeometry](../include/vela/equation/AvalancheGeometry.h) |
| P1 quasi-Fermi gradients, carrier averages and cell currents | [ElementQfGradient](../include/vela/discretization/ElementQfGradient.h), [ElementQfTransport](../include/vela/equation/ElementQfTransport.h) |
| Coupled charge and continuity contributions | [PoissonChargeVolume](../include/vela/equation/PoissonChargeVolume.h), [CoupledDDTransport](../src/equation/CoupledDDTransport.h) |
| Edge source partition and conservative cell distribution | [EdgeSource](../include/vela/discretization/EdgeSource.h) |
| Currents and ionization rates | [CurrentReconstruction](../include/vela/equation/CurrentReconstruction.h), [TriangleAvalanche](../include/vela/equation/TriangleAvalanche.h), [ElementAvalanche](../include/vela/equation/ElementAvalanche.h), [EdgeAvalanche](../include/vela/equation/EdgeAvalanche.h) |

In coupled DD, global Poisson charge inherits the continuity volume. A
material-local policy can replace that volume, with individual transport
overrides for electrons, holes and dopants. Signed transport charge takes
precedence over those overrides. SRH and Auger retain their own measure.
Continuity integration multiplies nodal rates by volume once. Edge and
element integrals already include their spatial weights.

The residual and continuity diagnostics dispatch to the same SG edge or
P1 element flux. The element Jacobian evaluates the same reconstruction on
perturbed local states. Contact integration projects that particle current
onto the outward normal of the boundary edge and applies charge and units.
The [flux tests](../tests/test_sg_flux.cpp) check both continuity rows and
boundary current. The [interface tests](../tests/test_mos_interface_charge.cpp)
check independent charge terms.

The scalar [Canali formula](../include/vela/physics/FieldMobility.h) is shared
by doping-dependent and IAL mobility and the coupled edge kernels. The model
entry points retain their input checks. The element law keeps its calibrated
field cutoff and derivative arithmetic. The [potential perturbation](../include/vela/numerics/FiniteDifference.h)
uses physical potential units for the coupled source and Jacobian paths.

## Newton steps and bias control

The [Newton driver](../src/solver/NewtonSolver.cpp) owns the nonlinear loop,
accepted iterate and failure handling. The [private declarations](../src/solver/NewtonInternal.h)
separate the following operations so that a diagnostic can request one step
without running a sweep.

- [State packing](../src/solver/NewtonState.cpp) preserves the coordinate frame
  of a saved solution. [Convergence](../src/solver/NewtonConvergence.cpp)
  defines residual scaling, carrier checks and global continuity constraints.
- [Linear systems](../src/solver/NewtonLinearSystem.cpp) apply regularization,
  row weights and optional two-sided L2 equilibration using the caller's
  linear solver. Ordinary solves and [step diagnostics](../src/solver/NewtonDiagnostics.cpp)
  use the same initial conditioning. The correction policy is explicit.
  Production refines the row-scaled equations. The step probe reapplies
  equilibration for each correction. Closure row replacement and guarded
  factor refinement retain their separate constraints.
- [Step control](../src/solver/NewtonStepControl.cpp) limits updates and can
  recorrect Poisson after clipping. [Arclength](../src/solver/NewtonArclength.cpp)
  exposes device equations and contact current functionals to continuation.

[Point solving](../src/simulation/DCSweepPointSolver.cpp) handles Newton,
Gummel, hybrid handoff, frozen replay, Poisson and a fixed-current contact.
The sweep still owns the outer voltage, resistor and current controllers.
[DCSweepHistory](../include/vela/simulation/DCSweepPredictor.h) tracks the
accepted **inner** device bias for extrapolation. A repeated boundary bias
replaces the seed without discarding the previous distinct bias. A retry
uses the accepted solution directly. [State storage](../src/simulation/DCSweepState.cpp)
binds HDF5 metadata to the current mesh and inputs and records the bias and
role of each checkpoint. Prepared input reuse leaves accepted bias history
local to each sweep.

## Device profiles and specialized operators

[Profile overrides](../scripts/vela_sdevice/deck_emit/profiles.py) and
[SLOT controls](../scripts/vela_sdevice/deck_emit/slot.py) are applied at
the corresponding stage of deck emission. The emitter and PN2D generator
share the [avalanche bundles](../scripts/vela_sdevice/avalanche_profiles.py).
Keep the current support, source mapping, density rule, volume policy and
mesh qualification together when selecting or rolling back the BV template.
See [PN2D validation](validation/pn2d_bv_validation.md) for its scope.

[CoupledLoadLineNewton](../include/vela/simulation/CoupledLoadLine.h) exposes
one bordered problem for the supported control laws. The [nonlinear iteration](../src/simulation/CoupledLoadLine.cpp)
owns acceptance. [Prediction](../src/simulation/LoadLinePrediction.cpp)
handles tangent and secant seeds. [Linearization](../src/simulation/LoadLineLinearSystem.cpp)
keeps the Schur and direct bordered updates together.

The DD and density-gradient operators share the [signed triangle measures](../include/vela/mesh/SignedAverageBox.h).
The helper uses the caller's length units and preserves negative shares on
obtuse cells. The [density-gradient box](../src/physics/DensityGradientBox.cpp)
retains its area checks and normalization. [Diagnostics](../src/physics/DensityGradientDiagnostics.cpp)
report the discrete residual independently of the [potential calculation](../src/physics/DensityGradientQuantumPotential.cpp).
Mixed Voronoi volumes have their own policy.

## SG edge flux

[SGEdgeFlux](../include/vela/discretization/SGEdgeFlux.h) evaluates one carrier
in mesh edge order. The caller supplies the coefficient, including the box
coupling for assembly or excluding it for terminal line flux. The numerical
kernels in [ScharfetterGummel](../src/discretization/ScharfetterGummel.cpp)
retain the equal-ni cancellation policy, BGN drift, packed potential precision,
and separate transport and Einstein densities for quantum electrons.

`CoupledDDAssembler::ContinuityEdge` selects the state representation for
residuals, term audits and edge diagnostics. The unit-coupling diagnostic keeps
its historical VariableNi fallback on zero-weight QF edges. Jacobian perturbations
use the same flux evaluator with worker-local endpoint states. Analytic
derivatives and matrix scatter stay in assembly. `ContactCurrent` supplies the
resolved QF drops and applies contact orientation and charge after evaluation.
Its extended-precision Fermi calculation retains the unrounded drop. Split-DD,
the BVMethods population operator, and element-QF currents have separate state
or geometry contracts.

## Solver Paths

`LinearSolver` performs exact prescribed-row substitution by default before
backend factorization and recovers the full update afterward. The core
`ConstraintElimination` API retains the affine boundary RHS and supports acyclic
contact dependencies. Coupled load-line and population-coordinate drivers identify
prescribed rows in the device Jacobian before bordering or changing coordinates.
State/residual arrays retain their original dimensions. The opt-out control and
backend exceptions are documented in the [configuration schema](config_schema.md).

The private [backend table](../src/solver/LinearBackend.h) maps exact names to
a solver route, reduction policy and precision. Factories check build and
runtime availability. A solver keeps its selected backend for its lifetime.
For backends supporting factor reuse, an identical compressed graph permits
symbolic reuse. Identical coefficients also permit a new RHS against existing
factors. A graph change or toggling constraint elimination invalidates both
levels, including retained reduced systems. Explicit numeric invalidation
preserves the symbolic analysis. Iterative and other non-retaining adapters
still perform their own setup.

[Fixed-system replay](../tests/regression/README.md#replaying-audited-matrices)
checks the matrix passed to the linear solver. The mesh, device model and
Newton convergence policy stay outside this interface.

The explicit `solver.coupled_operator: "bvmethods_tri3_qf"` profile routes
coupled carrier residuals, Jacobians, ledgers and terminal totals through
`BvMethodsCoupledRuntime`, retaining existing Poisson and constraint rows.
Population-coordinate SRH forms a compensated density-product difference and
its direct population tangents without reconstructing a quasi-Fermi split.
Shared recombination retains logarithmic factors outside separate exponential
range, and saturated source partials differentiate the value actually returned.
AV/AD range fallbacks preserve finite representable directions. See the
[arithmetic repair qualification](validation/bvmethods_physics_arithmetic_fix_2026-11-02.md).
The BVMethods [state/statistics/SG contract](bvmethods_operator_contract.md) is opt-in;
the default and PN2D operators retain their existing paths.

BVMethods and the standard assemblers share the projected Tri3 gradient,
vertex-box mobility averaging, and oriented Scharfetter-Gummel flux arithmetic.
The scalar and local AD paths share the Tri3 SG branch selection in both
continuity and avalanche current reconstruction. The BVMethods profile supplies
its Joyce-Dixon statistics, box measures, and avalanche source weights.

The BVMethods convergence callback requests one stateless physical evaluation
for its constrained residual, constrained carrier ledger and unconstrained
closure ledger. Boundary equations remain distinct. Element Lombardi prepares
node coefficients for the fixed owner mesh/doping/configuration; normal fields
and mobility tangents remain live. See the
[performance qualification](validation/bvmethods_t470p_round2_2026-10-29.md).

The BVMethods default `solver.state_variables: "potential_density"` mode stores physical
n/p as primary state alongside scaled potential. `BvMethodsCoupledRuntime`
directly seeds population derivatives in the shared Tri3 jets, uses a fixed-n/p
Poisson block and derives QF only for physical fields. `PopulationNewtonSolver`
uses the core load-line Newton service with a fixed-voltage scalar row for a
device-only solve; external-resistor sweeps use the same state and trial callbacks.
`PopulationState` owns per-trial positivity, while `DerivativeRecovery` optionally
chooses directly assembled approximate/full Jacobians without changing RHS.
`ArclengthSystem::predictState` lets this mode extrapolate positive carrier
populations in logarithmic coordinates independently of Newton's physical n/p
coordinates; the coupled continuation service retains prediction rollback.
Population archives store internal n/p alongside SI output fields and their
conversion scale, so same-unit restores bypass a lossy SI round trip. Population
solutions also retain original normalized psi separately from QF packedState.
`PopulationCoordinateNewton` is the production coordinate entry for population
Newton and resistor sweeps. `PrimaryVariableCoordinates` transforms states,
Jacobians, ports, prediction, protected writes and physical E metrics into Unit
coordinates, delegating to the single `CoupledLoadLineNewton` implementation.
There are no environment flags or duplicate Newton kernels. A state-local
physical `LoadLineResidual` is shared by scaled RHS and physical direction audit.
The after_protection policy starts Full per target and omits only mobility/AV
partials after protected writes, restoring Full after unprotected writes. It is
separate from the optional automatic bootstrap controller. Population default
stopping is explicitly native_approx; RHS mapping is unavailable outside its
calibrated domain, while valid physical E remains available.

The independent `vela_bvmethods_experiment` entry accepts `--experiment` and
`--checkpoint` requests outside the simulation JSON schema. All groups share its
binary; its scoped C++ sweep controls can enable the protected-model review,
read-only model-quality reports and authoritative packed initial states. The
standard entry never installs this scope. Diagnostics write separate attempt and
Newton ledgers, including intermediate failed retries and target clipping.
`reportModelQuality` cannot accept, reject, or replace a candidate; its Full
formula matches the automatic Full-candidate observation. Ordinary calls and
numerical defaults remain unchanged. The portable diagnostics supervisor checks
entry/report-only trajectory parity before P0 and explicitly qualifies outputs
before any bounded P1 run. Host paths and receipts are request data outside Git.

The C++ load-line validation flag `bootstrapModelGuardEnabled` is off by default.
When explicitly enabled with automatic recovery/full-step, it evaluates the
protected bootstrap prediction with multiprecision accumulation and requests
one same-state full-Jacobian review if no reliable decrease is predicted outside
the original physical gates. The linear-failure and model-failure paths share
one allowance until an actual update. JSON/CMD do not enable this experiment.
`CoupledLoadLineNewton::solve` also accepts optional caller-owned derivative
history and returns a copied final history. Ordinary calls still reset per solve;
experiments may carry only from an accepted state with matching numerical
contracts, and must not overwrite accepted history with a failed attempt.

The optional population potential archive bundle binds V0, the voltage unit and
reference origin to the mesh-qualified physical output. Matching restores reuse
psi bits; changed scales convert explicitly and stale bindings cannot be archived.
Both C++ and Python codecs validate the optional coordinate bundles. The Poisson
stage retains its computed n/p when publishing a population checkpoint.
The explicit experimental `population_sg_current: band_population` path uses
`BvMethodsPopulationSg` to form population/band SG arguments without subtracting
node QF values. Transport and AV share paired Bernoulli arithmetic and canonical
edge direction, retaining live physical AD derivatives. Effective ni supplies the
band differences under the existing BVMethods contract; GradQF fields still use
derived QF. The QF-based SG path remains the default. The shared explicit JD kernel uses
correctly rounded inverse-series coefficients. `BvMethodsPrimitiveState` separately
defines normalized population, band, reference-energy and AD current contracts;
this experimental interface has no JSON/CMD dispatch. See the
[primitive-state follow-up](validation/bvmethods_primitive_contract_2026-10-28.md).
For extreme BVMethods population columns, `ArclengthSystem::jacobianInColumns`
and `bootstrapJacobianInColumns` assemble J diag(T) directly in the element,
SRH, Poisson and boundary contracts. The matching terminal callback uses the
same basis. T is fixed for one linearization; the core returns T times the
linear direction to physical n/p before trial protection and raw update RMS.
The ordinary-state path retains its established arithmetic. Absolute Jacobian
APIs remain available for diagnostics, but may be unrepresentable for extreme
positive densities; they must not be multiplied by T after overflowing.
`ScaledProduct` rescues avoidable intermediate range loss in equilibration,
and diagnostics distinguish absent support from weighted underflow/overflow.
The opt-in `vela_coupled_frozen_replay` target tests archived linear systems
through the actual bordered-Newton core without requiring a full device scan.

Equilibrium Poisson initialization remains a separate scalar statistical problem.
The [implementation record](validation/potential_density_development_2026-10-28.md)
separates implemented interfaces from passed numerical qualifications; the
[predictor/archive follow-up](validation/potential_density_predictor_archive_2026-10-28.md)
records the subsequent fixed-target and restart checks.

The experimental `vela::experimental` NonLocalPath contracts in
`physics/NonlocalPathBandToBand.h` define SI configuration, actual band-state
dependencies, path records, separate signed pair-source integrals and versioned
remote Jacobian support. `NonlocalPathGeometry` adds private autonomous Tri3
path traversal, endpoint roots and specular reflection. `NonlocalPathPhononKernel`
evaluates a private homogeneous-Si, isothermal P1 phonon-assisted rate with
explicit reservoir windows and a unique Keldysh crossover. It preserves signed
generation/recombination and logarithms for underflow diagnostics.
`NonlocalPathSourceAssembly` adds geometry-derived vertex-box quadrature,
separate endpoint scatter and contact ledgers. Its frozen
`CoupledDDAssembler::experimentalNonlocalResidual` diagnostic adds both sources
inside the actual residual loop, before gauge/scaling/contact replacement;
partial path sets cannot enter that diagnostic. Constitutive band identity and
native window/source collection remain unqualified; derivatives are unevaluated.
The named private `NonlocalPathCellSource` alternative adds centroid chords,
Delaunay cell quadrature, band-fraction integrals and first-crossing energy
collection. It preserves the canonical N3 entry point. Its explicit frozen
population residual audit retains the strict reconstructed-state gate and
checks physical temperature; neither audit qualifies production dispatch or
the full native RHS. See the [C++ N4 record](validation/bvmethods_nonlocalpath_n4_cpp_closure_2026-10-16.md).
Frozen-density audits now keep ordinary SRH on the actual substituted population,
while the explicit quantum SRH coupling remains separate. A dedicated Poisson
observer uses the frozen charge, retains absolute dielectric edge contributions,
and matches the actual endpoint scaling/subtraction order. Private original-statistics,
Gamma transport and element-source controls do not add production configuration
dispatch; see the [actual-assembly follow-up](validation/bvmethods_nonlocalpath_n4_actual_assembly_2026-10-16.md).
These APIs are not dispatched by simulation configuration. Private entry points
are `test_nonlocalpath_contract`, `test_nonlocalpath_geometry`,
`test_nonlocalpath_phonon`, `test_nonlocalpath_source` and the uninstalled
geometry/source probes. See the [N1 record](validation/bvmethods_nonlocalpath_n1_2026-10-16.md)
and [N2 geometry record](validation/bvmethods_nonlocalpath_n2_2026-10-16.md), plus
the [N3 kernel record](validation/bvmethods_nonlocalpath_n3_2026-10-16.md) and
[N4 source investigation](validation/bvmethods_nonlocalpath_n4_2026-10-16.md).
The public local E2 model remains in `BandToBandTunnelingModel`.

Poisson-only:

1. Parse config and resolve relative paths from the config file directory.
2. Load mesh, material overrides, doping, fixed/interface charge, contacts, and
   optional explicit boundaries.
3. Assemble the finite-volume Poisson system.
4. Solve with the linear solver.
5. Write physical-voltage VTK output.

Drift-diffusion Gummel sweep:

1. Parse a `dc_sweep` deck.
2. For each accepted bias point, solve Poisson and electron/hole continuity
   subproblems with Scharfetter-Gummel fluxes.
3. Apply adaptive step control, retries, convergence checks, and optional VTK
   snapshots.
4. Write CSV rows with current, convergence, sweep, and requested diagnostic
   columns.

Coupled Newton:

1. Build the coupled Poisson/electron/hole residual.
2. Use analytic or finite-difference Jacobian options.
3. Apply damping and optional line search.
4. Use block or L2 residual norms with configurable weights/scales.
5. Optionally collect diagnostic history.

Newton is reachable through `simulation_type: "newton"` for a single configured
bias point and through `solver.method: "newton"` in DC sweeps. Gummel remains
the default DC-sweep method when no solver method is specified.

The experimental Newton report collector and independent `NewtonAuditScope`
are opt-in, bounded observers of existing classical-loop values. They copy
state, J/R, directions and line-search results without evaluating physics.
Reports and `ExactValueBits` comparison encoding run outside the solve; the
encoding preserves every aggregate field and floating-point bit pattern using
header-only Boost.PFR. It is not a restart format or a new convergence rule.
Split, quantum, recenter and recovery paths require separate qualification.

## Unit Scaling Boundary

Omitting `scaling` keeps legacy SI input behavior. Setting:

```json
"scaling": { "mode": "unit_scaling" }
```

uses common external TCAD input units at the schema boundary: um, cm^-3,
cm^2/(V s), V/cm, cm^-2, V, K, and eV. Inputs are normalized to the existing
solver kernel. The Poisson path also uses a scaled assembly and restores
physical voltage before returning or writing output.

## Implementation Boundaries

- Experimental `ialmob` transport is assembled through `IalTransport` and
  `IalElementMobility`: live element mobility and its nine potential derivatives
  feed the SG residual/Jacobian, terminal currents, and density recovery. The
  scalar `MobilityModel` API rejects this model to prevent a silent bulk fallback.
  It currently requires explicit native AverageBox geometry evidence, Si/SiO2
  Tri3 geometry, and a 300 K classical configuration without avalanche. See
  [current LDMOS validation](validation/templates_ldmos_current_status.md) for
  the distinction between local formula checks and self-consistent D4 curves.
- Device-level calibration and cross-tool claims require a checked-in
  `reference_tcad/` fixture with an explicit acceptance boundary.
- `LatticeHeatAssembler` and the `lattice_heat_probe` executable provide
  independent steady Tri3 conduction with temperature-dependent conductivity,
  prescribed cell heat sources and explicit Robin thermodes. Geometry conversion
  is explicit; thermal quantities are SI per unit width. This prescribed-source
  tool remains separate from electrical DC sweeps. See the
  [thermal operator report](validation/templates_ldmos_d0_thermal_operator_2026-09-12.md).
- `ElectrothermalAssembler` and the shared `solveElectrothermalPoint` service couple
  four SI unknowns per node: potential, electron/hole quasi-Fermi potentials and
  lattice temperature. `SiliconThermalPhysics`, temperature-aware IALMob and
  `ThermalSgCurrent` provide the analytic Jacobian. Default lattice heat uses the
  same discrete carrier currents and band-edge work; Thermodynamic, Peltier and
  RecGenHeat are not enabled. Explicit native geometry, ideal electron contacts
  and finite hole recombination boundaries are scoped to the audited LDMOS model.
  `simulation_type: "electrothermal_dc_sweep"` uses this service in process for
  initialization, Poisson gate prebias, four-equation drain continuation, failed
  step reduction, checkpoints and current/temperature/heat output. The separate
  `electrothermal_probe` CLI calls the same point solver for compatibility.
  Legacy `dc_sweep` remains isothermal. The configuration and integrated
  qualification boundaries are documented in the [schema](config_schema.md#explicit-electrothermal-dc-entry)
  and [current LDMOS status](validation/templates_ldmos_current_status.md).
- BV sweeps report diagnostic max field/current jump/non-convergence markers,
  not calibrated breakdown voltages.
- CV sweeps use finite-difference terminal charge, not AC small-signal
  admittance extraction.
- The Poisson driver supports Schottky electrostatic boundaries. In DC
  sweeps, Gummel uses the `dirichlet_barrier` prototype. Coupled Newton
  supports explicitly configured `thermionic_robin` voltage contacts with
  positive electron and hole emission velocities. The thermionic boundary
  fixes electrostatic potential and imposes carrier flux in the continuity
  equations. See the [contact configuration](config_schema.md#contacts).
