#pragma once

#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/UnitScaling.h"
#include "vela/core/Types.h"
#include "vela/simulation/CurveSweep.h"
#include "vela/mesh/DeviceMesh.h"
#include "vela/post/ContactCurrent.h"
#include "vela/post/TerminalCharge.h"
#include "vela/post/StoredCharge.h"
#include "vela/simulation/PseudoArclength.h"
#include "vela/simulation/QfBoundsGuard.h"
#include "vela/solver/GummelSolver.h"
#include "vela/solver/NewtonSolver.h"
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace vela {

struct BVReverseCriteria {
    Real maxElectricField_V_per_m = 0.0;
    Real currentJumpRatio = 0.0;
    bool nonConvergenceBreakdown = true;
    /// Terminal-current stop criteria (Sentaurus BreakCriteria{Current(...)}),
    /// evaluated on `currentContact` in A/um for every sweep mode. Zero (abs)
    /// or NaN (min/max) disables a criterion.
    Real currentAbs_A_per_um = 0.0;
    Real currentMin_A_per_um = std::numeric_limits<Real>::quiet_NaN();
    Real currentMax_A_per_um = std::numeric_limits<Real>::quiet_NaN();
    std::string currentContact;

    // Device-side terminal voltage, including in a load-line sweep.
    std::string voltageContact;
    Real voltageAbs_V = 0.0;
    Real voltageMin_V = std::numeric_limits<Real>::quiet_NaN();
    Real voltageMax_V = std::numeric_limits<Real>::quiet_NaN();

    std::string voltageCriterion(Real voltage) const
    {
        if (voltageAbs_V > 0 && std::abs(voltage) >= voltageAbs_V) return "voltage_abs";
        if (voltage <= voltageMin_V) return "voltage_min";
        if (voltage >= voltageMax_V) return "voltage_max";
        return {};
    }

    bool hasCurrentCriteria() const
    {
        return currentAbs_A_per_um > 0.0 || !std::isnan(currentMin_A_per_um) ||
            !std::isnan(currentMax_A_per_um);
    }
};

struct ContactEdgeDiagnosticsConfig {
    bool enabled = false;
    std::vector<std::string> contacts;
    std::string csvFile;
};

struct TerminalBalanceDiagnosticsConfig {
    bool enabled = false;
    std::vector<std::string> contacts;
    std::string csvFile;
};

struct SrhBalanceDiagnosticsConfig {
    bool enabled = false;
    std::string material = "Si";
    std::string drainContact = "drain";
    std::string substrateContact = "substrate";
    std::vector<std::string> kclContacts;
    std::string csvFile;
    /// A point is resolved only when |Id|/|KCL residual| reaches this margin.
    Real resolutionMarginRatio = 10.0;
};

struct TransportDiagnosticsConfig {
    bool enabled = false;
};

struct ContinuityBalanceDiagnosticsConfig {
    bool enabled = false;
    std::vector<std::string> contacts;
    std::string csvFile;
};

struct SgAvalancheEdgeDiagnosticsConfig {
    bool enabled = false;
    std::string csvFile;
};

struct PathIonizationDiagnosticsConfig {
    bool enabled = false;
    std::string csvFile;
    /// Optional ordered, one-row-per-segment path trace.  This preserves the
    /// geometry and local field/alpha support needed for external path audits.
    std::string segmentsCsvFile;
    std::size_t maxPaths = 1;
    std::size_t breakRank = 0;
    Real breakValue = 1.0;
    std::string drivingForce = "solver";
    /// Stop tracing once the electrostatic field falls below this SI value.
    /// Zero retains the complete monotone path to the mesh boundary.
    Real stopField_V_per_m = 0.0;
    /// Optional carrier-specific support cutoffs on the already traced shared
    /// geometric path. Zero inherits the full path selected by stopField.
    Real electronStopField_V_per_m = 0.0;
    Real holeStopField_V_per_m = 0.0;
    /// carrier_integral_arithmetic or carrier_alpha_length_arithmetic.
    std::string meanDefinition = "carrier_integral_arithmetic";
    /// path_mean (validated default) or carrier_integrals (audit alternative).
    std::string breakOrdering = "path_mean";
    std::string tracingMode = "edge_graph"; ///< edge_graph or continuous_cell.
    /// Retain one path per local maximum by default; narrower compatibility
    /// modes can merge nearby maxima.
    std::string pathRetention = "distinct_local_maxima";
    /// Reconstructed nodal maxima are the validated P1 path seeds; element
    /// maxima remain available as an audit alternative.
    std::string seedMode = "nodal_local_maxima";
    /// Path tangent: reconstructed field, true SG current, or an explicit
    /// quasi-Fermi-gradient diagnostic direction.
    std::string tracingVector = "electric_field";
    /// Carrier-current directions below this fraction of the global nodal
    /// current maximum are numerically unobservable and fall back to E.
    Real tracingCurrentRelativeFloor = 1.0e-8;
    /// QF gradients below this fraction of the corresponding global nodal
    /// maximum are directionally unobservable and fall back to electric field
    /// in sentaurus_eparallel_adaptive mode.
    Real tracingQfRelativeFloor = 5.1e-3;
    std::string tracingDirection = "bidirectional"; ///< bidirectional/along_vector/opposite_vector.
    Real seedField_V_per_m = 0.0; ///< Optional local-maximum qualification.
    std::optional<Real> seedPeakWindow_V_per_m; ///< Seed all cells within this window of the global peak.
};

struct TriangleGssSourceDiagnosticsConfig {
    bool enabled = false;
    std::string csvFile;
};

struct BVProcessProbeDiagnosticsConfig {
    bool enabled = false;
    std::string csvFile;
};

struct AvalancheInternalSourceCurrentAuditConfig {
    bool enabled = false;
    std::string csvFile;
    std::string summaryFile;
};

struct ReleaseBVConfigAuditConfig {
    bool enabled = false;
    std::string csvFile;
    std::string summaryFile;
    Real diagnosticReferenceAScale = 2.0;
    Real diagnosticReferenceBScale = 1.05;
    std::string diagnosticReferenceSourceMappingMode = "edge_F_edge_alpha_edge_G_to_node";
    Real diagnosticReferenceQGFull_A_per_um = 0.0;
    Real diagnosticReferenceQGJunction_A_per_um = 0.0;
};

struct TerminalCurrentMethodCompareDiagnosticsConfig {
    bool enabled = false;
    std::vector<std::string> contacts;
    std::string csvFile;
};

struct PoissonDirichletReactionDiagnosticsConfig {
    bool enabled = false;
    std::vector<std::string> contacts;
    std::string csvFile;
};

struct NewtonHistoryDiagnosticsConfig {
    bool enabled = false;
    std::string csvFile;
    std::string attemptsCsvFile;
    std::string iterationsCsvFile;
    /// Optional directory for parent, initial, and final states of rejected
    /// nonlinear attempts. Empty keeps the diagnostic disabled.
    std::string rejectedStateDirectory;
};

struct ContactCurrentQfFloorDiagnosticsConfig {
    bool enabled = false;
    std::vector<std::string> contacts;
};

struct SweepDiagnosticsConfig {
    TerminalBalanceDiagnosticsConfig terminalBalance;
    SrhBalanceDiagnosticsConfig srhBalance;
    ContactEdgeDiagnosticsConfig contactEdge;
    TransportDiagnosticsConfig transport;
    ContinuityBalanceDiagnosticsConfig continuityBalance;
    SgAvalancheEdgeDiagnosticsConfig sgAvalancheEdges;
    PathIonizationDiagnosticsConfig pathIonizationIntegrals;
    TriangleGssSourceDiagnosticsConfig triangleGssSources;
    BVProcessProbeDiagnosticsConfig bvProcessProbe;
    AvalancheInternalSourceCurrentAuditConfig avalancheInternalSourceCurrentAudit;
    ReleaseBVConfigAuditConfig releaseBVConfigAudit;
    TerminalCurrentMethodCompareDiagnosticsConfig terminalCurrentMethodCompare;
    PoissonDirichletReactionDiagnosticsConfig poissonDirichletReaction;
    NewtonHistoryDiagnosticsConfig newtonHistory;
    QfBoundsDiagnosticsConfig qfBounds;
    ContactCurrentQfFloorDiagnosticsConfig contactCurrentQfFloor;
};

struct SweepPredictorConfig {
    std::string mode = "none";
    std::vector<std::string> fields;
    Real maxExtrapolationRatio = 2.0;
    bool retryFromAcceptedOnFailure = false;
    bool stabilizePopulationExtrapolation = false;
};

struct SweepBranchAcceptanceConfig {
    bool terminalCurrentConsistency = false;
    Real minTerminalCurrentRatio = 0.0;
    bool terminalKcl = false;
    std::vector<std::string> terminalKclContacts;
    Real minCurrentToKclRatio = 0.0;
    bool psiPhinJump = false;
    Real maxPsiPhinJump_V = 0.0;
    bool carrierDensityJump = false;
    Real maxElectronDensityJumpDex = 0.0;
    Real maxElectronDensityJumpP95AbsDex =
        std::numeric_limits<Real>::infinity();
};

struct SweepArclengthConfig {
    bool enabled = false;
    /// Arclength predictor type. Only "tangent" is currently supported.
    std::string predictor = "tangent";
    /// Numerical parameters forwarded to PseudoArclengthContinuation. The bias
    /// voltage acts as the continuation parameter lambda.
    PseudoArclengthConfig core;
    /// Finite-difference step (in volts) used to estimate dF/dV at the active contact.
    Real biasFiniteDifferenceStep_V = 1.0e-4;
    /// Optional impact-ionization source Jacobian used only by the arclength
    /// tangent and corrector. Empty preserves the main Newton configuration.
    std::string sourceJacobianMode;
    /// Optional earlier converged state used with the sweep start state to form
    /// the first branch tangent by a secant.  This avoids relying on a single,
    /// potentially ill-scaled Jacobian tangent at the restart point.
    std::string initialSecantStateFile;
    Real initialSecantBias_V = std::numeric_limits<Real>::quiet_NaN();
};

struct SweepContinuationConfig {
    SweepPredictorConfig predictor;
    bool predictorConfigured = false;
    SweepBranchAcceptanceConfig branchAcceptance;
    SweepArclengthConfig arclength;
};

struct SweepInitializationConfig {
    std::string mode = "none";
    int poissonMaxIter = 0; ///< Positive: complete nonlinear Poisson initialization; zero: legacy single block step.
    std::string diagnosticCsv;
    std::string writeStateFile;
};

struct ExternalResistorControlConfig {
    bool enabled = false;
    bool prescribedCurrent = false;
    std::string solver = "nested_scalar";
    // An absent override retains the terminal report convention.
    std::optional<std::string> coupledCurrent;
    Real resistance_ohm_um = 0.0;
    /// Authoritative physical resistance for the coupled population residual.
    std::optional<ArithmeticReal> decimalResistance_ohm_um;
    Real currentDirection = 1.0;
    Real initialInnerVoltage_V = 0.0;
    Real residualTolerance_V = 1.0e-6;
    std::string loadLineConvergenceMode = "enforce";
    /// auto selects report for native_approx population stopping, enforce otherwise.
    std::string physicalAcceptanceMode = "auto";
    Real coupledVoltageCoefficient = 1.0;
    Real voltageTolerance_V = 1.0e-8;
    Real maxInnerVoltageStep_V = 0.1;
    int maxBracketSteps = 200;
    int maxIterations = 40;
    Real coupledEquationTolerance = 1.0e-8;
    Real currentDirectionalStep = 1.0e-5;
    Real coupledDampingFactor = 1.0;
    int coupledMaxLineSearchSteps = 12;
    std::string coupledStepControl = "quasistationary";
    Real coupledInitialOuterStep_V = 0.0;
    Real coupledMinOuterStep_V = 1.0e-6;
    Real coupledMaxOuterStep_V = 0.0;
    Real coupledOuterGrowthFactor = 1.5;
    Real coupledOuterShrinkFactor = 0.5;
    int coupledMaxStepRetries = 12;
    bool coupledApplyDeviceUpdateLimit = true;
    bool coupledPositiveDensityUpdates = false;
    std::string coupledLineSearchMode = "merit";
    std::string coupledLinearSolver = "direct_bordered";
    bool coupledExtendedPrecisionFallback = false;
    bool coupledPreserveContactPotential = false;
    bool coupledQfRecenter = false;
    std::string coupledStatePredictor = "none";
    Real coupledFilterGamma = 1.0e-4;
    Real coupledFilterEnvelopeFactor = 2.0;
    bool coupledInexactDeviceForcingEnabled = false;
    Real coupledInexactDeviceToleranceMax = 1.0e-8;
    Real coupledInexactLoadActivationRatio = 10.0;
    bool coupledInexactZeroConvergedResidual = false;
    bool coupledLinearizationAudit = false;
    int coupledDiagnosticMinUpdates = 0;
    DensityUpdateConvergenceConfig coupledUpdateConvergence;
    bool coupledContinuationEnabled = false;
    bool coupledRetryAcceptedSeed = true;
    Real coupledPredictedInnerStep_V = 0.0;
    std::string coupledInnerStepSource;
    std::string coupledInnerStepReason;
};

struct VoltageToCurrentControlConfig {
    bool enabled = false;
    Real switchVoltage_V = 0.0;
    Real currentDirection = 1.0;
    std::vector<Real> currentPoints_A_per_um;
    Real currentTolerance_A_per_um = 1.0e-10;
    Real voltageTolerance_V = 1.0e-8;
    Real maxInnerVoltageStep_V = 0.05;
    int maxBracketSteps = 200;
    int maxIterations = 40;
};

struct BoundaryControlPersistenceConfig {
    std::string evaluationCsv;
    std::string checkpointDirectory;
    bool resume = false;
    Real predictorMaxStepFactor = 4.0;
    int preferredMaxEvaluations = 3;
    bool adaptiveDeviceContinuation = false;
    bool adaptiveOuterContinuation = false;
};

struct ArithmeticSweepVoltageControls {
    ArithmeticReal start = 0, stop = 0, step = 0, initialStep = 0, minStep = 0, maxStep = 0;
    ArithmeticReal growthFactor = 1, shrinkFactor = 0.5;
    std::vector<ArithmeticReal> biasPoints, vtkBiasPoints;
};

/// Additional voltage boundary on the same normalized ramp as sweep.contact.
struct SweepVoltageGoal {
    std::string contact;
    Real start_V;
    Real stop_V;

    Real at(Real bias, Real start, Real stop) const
    {
        if (bias == start) return start_V;
        if (bias == stop) return stop_V;
        return std::lerp(start_V, stop_V, (bias - start) / (stop - start));
    }
};

struct DCSweepConfig {
    CurveSweepMode mode = CurveSweepMode::IV;
    std::string contact;
    Real start = 0.0;
    Real stop = 0.0;
    Real step = 0.0;
    Real initialStep = 0.0;
    std::vector<Real> biasPoints;
    Real minStep = 0.0;
    Real maxStep = 0.0;
    Real growthFactor = 1.0;
    /// fixed (legacy) or newton_iterations for ordinary Newton voltage sweeps.
    std::string stepGrowthMode = "fixed";
    bool stopBelowMinimumStep = false;
    bool preserveStepAfterOutputClip = false;
    Real shrinkFactor = 0.5;
    int maxRetries = 5;
    bool stopOnFailure = true;
    std::string currentContact;
    bool writeVtk = false;
    std::string vtkPrefix;
    /// `legacy` (ASCII .vtk with every diagnostic array) or `vtu` (XML with
    /// Sentaurus TDR data names, see vela/io/VtuWriter.h).
    std::string vtkFormat = "legacy";
    /// TDR field requests for `vtu` output (`Name` or `Name/Vector`); empty = all.
    std::vector<std::string> vtkFields;
    bool vtkBinary = false;
    bool vtkBoxTransport = false;
    bool vtkAverageBoxElectricField = false;
    /// Opt-in frontend metadata; absent preserves the legacy VTU bytes.
    bool vtkFieldDataEnabled = false;
    std::vector<std::pair<std::string, std::string>> vtkFieldDataStrings;
    std::vector<std::pair<std::string, Real>> vtkFieldDataValues;
    /// Biases the adaptive sweep must land on exactly; a VTK file is written at
    /// each of them even when `writeVtk` is false.
    std::vector<Real> vtkBiasPoints;
    std::vector<Real> mandatoryBiasPoints;
    /// Append electron/hole/total current columns for every mesh contact.
    bool csvAllContacts = false;
    bool dopingWellCurrent = false;
    std::string csvFile = "dc_sweep.csv";
    std::string initialStateFile;
    std::string writeStateFile;
    std::string writeSecantFile;
    std::string resumeSecantFile;
    bool frozenStateComputeCurrent = false;
    /// Supply coordinate of a saved load-line point, not a new circuit solve.
    std::optional<Real> frozenSupplyVoltage_V;
    // Authoritative stage controls. Existing binary64 sweep callers continue
    // using the compatibility fields above.
    std::optional<ArithmeticSweepVoltageControls> arithmeticVoltageControls;
    SweepInitializationConfig initialization;
    ExternalResistorControlConfig externalResistor;
    VoltageToCurrentControlConfig voltageToCurrent;
    std::string fixedCurrentContact;
    Real fixedCurrent_A_per_um = 0.0;
    BoundaryControlPersistenceConfig boundaryControl;
    std::string writeStateEveryPointPrefix;
    /// Optional diagnostic history for accepted adaptive steps between
    /// requested bias points. writeStateFile remains the rolling checkpoint.
    std::string writeStateEveryAcceptedStepPrefix;
    std::string chargeContact;
    std::vector<std::string> chargeRegions;
    Real chargeContactRadius = 0.0;
    bool chargePerMeter = true;
    Real chargeDepth_m = 1.0;
    std::vector<TerminalChargeConfig> terminalCharges;
    bool storedChargeEnabled = false;
    StoredChargeConfig storedCharge;
    std::vector<SweepVoltageGoal> voltageGoals;
    BVReverseCriteria breakdown;
    SweepDiagnosticsConfig diagnostics;
    SweepContinuationConfig continuation;
    UnitScalingConfig scaling;
};

/// Inspect the exact voltage controls with the same parser used by a sweep.
std::optional<ArithmeticSweepVoltageControls> readArithmeticSweepVoltageControls(
    const nlohmann::json& deck, const std::filesystem::path& deckDirectory = {});

struct DCSweepPoint {
    Real voltage = 0.0;
    Real bias = 0.0;
    Real innerVoltage_V = 0.0;
    Real outerVoltage_V = 0.0;
    Real seriesResistance_ohm_um = 0.0;
    Real loadLineResidual_V = 0.0;
    Real targetCurrent_A_per_um = 0.0;
    Real currentBoundaryResidual_A_per_um = 0.0;
    int boundaryControlEvaluations = 0;
    std::string boundaryControlMode;
    Real electronCurrent = 0.0;
    Real electronDriftCurrent = 0.0;
    Real electronDiffusionCurrent = 0.0;
    Real holeCurrent = 0.0;
    Real holeDriftCurrent = 0.0;
    Real holeDiffusionCurrent = 0.0;
    Real totalCurrent = 0.0;
    bool converged = false;
    int iterations = 0;
    std::string solverMethod;
    int gummelIterations = 0;
    int newtonIterations = 0;
    std::string handoffStage;
    std::string newtonConvergenceReason;
    Real finalPsiResidualNorm = 0.0;
    Real finalElectronContinuityResidualNorm = 0.0;
    Real finalHoleContinuityResidualNorm = 0.0;
    int carrierRowViolations = 0;
    Real carrierRowMaxRatio = 0.0;
    bool globalContinuityClosureSatisfied = true;
    bool globalElectronContinuityClosureQualified = false;
    bool globalHoleContinuityClosureQualified = false;
    Real globalElectronContinuityClosureRatio = 0.0;
    Real globalHoleContinuityClosureRatio = 0.0;
    Real globalElectronContinuityClosureMismatch = 0.0;
    Real globalHoleContinuityClosureMismatch = 0.0;
    Real globalElectronContactFlux = 0.0;
    Real globalHoleContactFlux = 0.0;
    Real globalElectronIntegratedSource = 0.0;
    Real globalHoleIntegratedSource = 0.0;
    // Additional diagnostic scales retain assembler units, independently of
    // the physical terminal-current scales recorded in validationDiagnostics.
    std::array<Real, 2> globalAbsoluteMismatch{};
    std::array<Real, 2> globalNetScale{};
    std::array<Real, 2> globalContactNodeFluxAbsSum{};
    std::array<Real, 2> globalSourceAbsSum{};
    bool carrierRowRecoveryAttempted = false;
    int carrierRowRecoveryElectronRows = 0;
    int carrierRowRecoveryHoleRows = 0;
    int carrierRowRecoveryDensityPasses = 0;
    int carrierRowRecoveryCycles = 0;
    Real carrierRowRecoveryMaxDensityRelativeChange = 0.0;
    Real carrierRowRecoveryMaxPsiDelta_V = 0.0;
    Real carrierRowRecoveryMaxDensityRatio = 0.0;
    Real attemptedStep = 0.0;
    Real acceptedStep = 0.0;
    int retryCount = 0;
    Real terminalCharge = 0.0;
    Real capacitance = 0.0;
    std::vector<std::pair<std::string, Real>> terminalChargeValues;
    std::vector<std::pair<std::string, Real>> terminalCapacitanceValues;
    std::vector<std::pair<std::string, Real>> extraFields;
    Real maxElectricField = 0.0;
    Real currentJumpRatio = 0.0;
    bool breakdownDetected = false;
    Real breakdownVoltage = 0.0;
    std::string breakdownCriterion;
    /// Contact currents of every mesh contact (internal units) when
    /// `csv_all_contacts` is on: name -> (electron, hole, total).
    std::vector<std::pair<std::string, std::array<Real, 3>>> contactCurrents;
    /// Field names requested for the `.vtu` export that were not written.
    std::vector<std::string> skippedVtkFields;
    bool failed = false;
    Real lastStableBias = 0.0;
    Real failedBias = 0.0;
    std::string failureReason;
    std::string newtonFailureClass;
    std::string failureDiagnosticsJson;
    NewtonFailureDiagnostics newtonFailureDiagnostics;
    std::string validationDiagnostics;
    int qfBoundsViolations = 0;
    bool qfBoundsRecovered = false;
    std::string predictorMode;
    bool predictedInitialState = false;
    std::string branchAcceptanceStatus;
    std::string branchAcceptanceReason;
    Real terminalCurrentConsistencyRatio = 1.0;
    Real terminalKclResidual = 0.0;
    Real currentToTerminalKclRatio = 0.0;
    Real psiPhinMaxJump_V = 0.0;
    Real electronDensityJumpMedianDex = 0.0;
    Real electronDensityJumpP95AbsDex = 0.0;
    Real electronDensityJumpMaxAbsDex = 0.0;
    Index electronDensityJumpMaxNode = -1;
    std::string outputCsv;
    std::string outputVtk;
};

struct TerminalKclAcceptanceEvaluation {
    Real residual = 0.0;
    Real currentMagnitude = 0.0;
    Real currentToResidualRatio = 0.0;
    bool satisfied = true;
};

namespace detail {

TerminalKclAcceptanceEvaluation evaluateTerminalKclAcceptance(
    Real monitoredCurrent,
    const std::vector<Real>& terminalCurrents,
    Real minCurrentToResidualRatio);

} // namespace detail

struct ReleaseBVConfigAuditMetadata {
    bool enabled = false;
    std::string model;
    std::string couplingMode;
    std::string drivingForce;
    std::string parameterSet;
    Real aScale = 1.0;
    Real bScale = 1.0;
    Real switchField_V_per_cm = 0.0;
    Real minimumField_V_per_cm = 0.0;
    std::string smoothing;
    Real electronRefDens_cm3 = 0.0;
    Real holeRefDens_cm3 = 0.0;
    std::string sourceMappingMode;
    std::string currentMagnitudeMode;
    std::string lambdaAva;
    Real depth2D_um = 1.0;
    std::string currentNormalization;
    std::string qGNormalization;
    std::string auditCsvFile;
    std::string auditSummaryFile;
};

struct DCSweepResult {
    DeviceMesh mesh;
    std::vector<DCSweepPoint> points;
    std::optional<ReleaseBVConfigAuditMetadata> releaseBVConfigAudit;
};

class DCSweep {
public:
    /// Default caches for sequential requests. Each solve receives fresh copies;
    /// no accepted/rejected nonlinear state is carried between requests.
    explicit DCSweep(bool reusePreparedInputs = true, bool reuseLinearAnalysis = true)
        : reusePreparedInputs_(reusePreparedInputs || reuseLinearAnalysis),
          reuseLinearAnalysis_(reuseLinearAnalysis) {}
    /// Clear on rejected/invalid worker requests; never retain rejected states.
    void clearLinearContext() const {
        sequentialLinearSolver_.reset();
        sequentialJacobianStructure_.reset();
    }
    std::vector<DCSweepPoint> run(const std::string& configFile) const;
    DCSweepResult runWithResult(const std::string& configFile) const;
private:
    struct PreparedInputs;
    bool reusePreparedInputs_;
    bool reuseLinearAnalysis_;
    mutable std::shared_ptr<LinearSolver> sequentialLinearSolver_;
    mutable std::shared_ptr<CoupledDDAssembler::StructureCache> sequentialJacobianStructure_;
    mutable std::shared_ptr<PreparedInputs> preparedInputs_;
};

} // namespace vela
