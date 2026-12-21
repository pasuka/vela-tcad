#pragma once

#include "vela/core/ArithmeticPrecision.h"
#include "vela/numerics/BankRose.h"
#include "vela/simulation/PseudoArclength.h"
#include "vela/simulation/LoadLineResidual.h"
#include "vela/solver/LinearSolver.h"
#include "vela/solver/LinearRefinement.h"
#include "vela/solver/DensityUpdateConvergence.h"
#include "vela/solver/DerivativeRecovery.h"
#include "vela/simulation/BorderedLoadLineSystem.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <optional>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace vela {

struct CoupledLoadLineConfig {
    derivative_recovery::PredictorPolicy predictorPolicy = derivative_recovery::PredictorPolicy::None;
    int maxIterations = 40;
    /// Default-off bounded diagnostic: suppress early convergence for at most
    /// three accepted updates. Residual tolerances and line search still apply.
    int diagnosticMinUpdates = 0;
    Real equationTolerance = 1.0e-8;
    Real loadLineTolerance_V = 1.0e-6;
    /// Report mode keeps the scalar equation and diagnostics, but not its stopping gate.
    bool enforceLoadLineConvergence = true;
    /// Explicit validation control: review protected bootstrap models before applying.
    /// Does not change the physical RHS, population protection or stopping gates.
    bool bootstrapModelGuardEnabled = false;
    /// Read-only candidate model diagnostics. Never participates in selection.
    bool reportModelQuality = false;
    /// Coefficient of the continuation voltage in the scalar boundary row:
    /// voltageCoefficient * lambda + R * I - outer = 0.  The default 1
    /// recovers a physical series resistor; 0 gives a directly augmented
    /// current-control row without changing the device equations.
    Real voltageCoefficient = 1.0;
    /// Authority for the resistance in the active coordinates of this solver.
    std::optional<ArithmeticReal> decimalResistance;
    Real currentDirectionalStep = 1.0e-5;
    Real dampingFactor = 1.0;
    int maxLineSearchSteps = 12;
    Real maxVoltageUpdate_V = 1.0;
    bool applyVoltageUpdateLimit = true;
    bool applyDeviceUpdateLimit = true;
    std::string lineSearchMode = "merit";
    // Used by solvePopulation for the fixed-voltage device solve.
    BankRoseConfig bankRose;
    bool recordBankRoseHistory = false;
    // report_only evaluates the merit backtracking policy for diagnostics,
    // but applies alpha=1. Separate device/voltage limits remain explicit.
    Real filterGamma = 1.0e-4;
    /// Maximum growth of each residual block relative to its solve-entry
    /// scale. A large circuit residual must never relax the device-PDE cap,
    /// and repeated accepted steps must not ratchet either envelope upward.
    Real filterEnvelopeFactor = 2.0;
    /// Optional block-inexact forcing.  Far from scalar-row closure the device
    /// block keeps equationTolerance.  As |load residual| enters
    /// inexactLoadActivationRatio * loadLineTolerance_V, the effective device
    /// tolerance grows geometrically toward inexactDeviceToleranceMax.  The
    /// same scale is used by convergence, merit, and residual-filter tests.
    bool inexactDeviceForcingEnabled = false;
    Real inexactDeviceToleranceMax = 1.0e-8;
    Real inexactLoadActivationRatio = 10.0;
    /// Linearization of the coupled device/circuit Newton step.  The direct
    /// bordered mode factors [J F_V; R I_x 1+R I_V] as one matrix and therefore
    /// remains applicable when the voltage-controlled device block J is singular.
    std::string linearSolver = "schur";
    /// Inexact-Newton block policy: once the PDE block is already within its
    /// requested tolerance, do not amplify its small residual through a
    /// near-singular device Jacobian while correcting the circuit equation.
    bool zeroConvergedDeviceResidual = false;
    /// Opt-in JVP audit for the raw bordered direction.  This evaluates an
    /// extra device Jacobian and two terminal-current residuals per Newton
    /// iteration, so production runs keep it disabled.
    bool linearizationAuditEnabled = false;
    /// Opt-in correction of the direct bordered solve using a multiprecision
    /// defect of the original unscaled system. Zero preserves the existing
    /// solve path. This is a linear accuracy control, not a nonlinear criterion.
    int directRefinementSteps = 0;
    /// Opt-in wider factorisation fallback. Original-system gates stay unchanged.
    bool extendedPrecisionFallback = false;
    /// Always perform this many original-system defect corrections, even when
    /// the first factor solve already passes. Zero is the explicit legacy path.
    int minimumOriginalCorrections = 0;
    bool reuseBorderedAnalysis = false;
    bool bvMethodsEftDefect = false;
    bool eftLinearDefectWithoutMp100 = false;
    DensityUpdateConvergenceConfig updateConvergence;

    auto linearDefectEvaluator(bool pardiso) const {
        if (eftLinearDefectWithoutMp100)
            return linear_refinement::eftDefectWithoutMp100;
        if (bvMethodsEftDefect && pardiso)
            return linear_refinement::eftDefect;
        return linear_refinement::highPrecisionDefect;
    }
};

template<class Scalar = Real>
inline Scalar coupledEffectiveEquationTolerance(
    const CoupledLoadLineConfig& config,
    std::type_identity_t<Scalar> loadResidual)
{
    if (!config.inexactDeviceForcingEnabled)
        return config.equationTolerance;
    const Scalar loadRatio = std::abs(loadResidual) / Scalar(config.loadLineTolerance_V);
    const Scalar activationRatio = Scalar(config.inexactLoadActivationRatio);
    if (!std::isfinite(loadRatio) ||
        loadRatio >= activationRatio) {
        return config.equationTolerance;
    }
    const Scalar closure = std::clamp(
        Scalar{1} - loadRatio / activationRatio, Scalar{0}, Scalar{1});
    const Scalar logStrict = std::log(Scalar(config.equationTolerance));
    const Scalar logMaximum = std::log(Scalar(config.inexactDeviceToleranceMax));
    return std::exp(logStrict + closure * (logMaximum - logStrict));
}

template<class Scalar>
inline Scalar coupledNormalizedMerit(const CoupledLoadLineConfig& config,
                                    Scalar equationResidual, Scalar loadResidual)
{
    return std::max(equationResidual / coupledEffectiveEquationTolerance<Scalar>(config, loadResidual),
                    std::abs(loadResidual) / Scalar(config.loadLineTolerance_V));
}

inline Real coupledLinearizedDeviceTolerance(
    const CoupledLoadLineConfig& config,
    Real loadResidual)
{
    // Tangential zero-RHS following is safe only while the PDE block is inside
    // the *current* forcing tolerance.  Using the eventual maximum cap here
    // lets a trial leave the active tolerance and then repeatedly suppresses
    // the corrective PDE right-hand side.
    return coupledEffectiveEquationTolerance(config, loadResidual);
}

template<class Scalar = Real>
inline bool coupledResidualFilterAccepts(
    const CoupledLoadLineConfig& config,
    std::type_identity_t<Scalar> equationResidual,
    std::type_identity_t<Scalar> loadResidual,
    std::type_identity_t<Scalar> trialEquationResidual,
    std::type_identity_t<Scalar> trialLoadResidual,
    std::type_identity_t<Scalar> alpha,
    std::type_identity_t<Scalar> anchoredEquationEnvelopeScale =
        std::numeric_limits<Scalar>::quiet_NaN(),
    std::type_identity_t<Scalar> anchoredLoadEnvelopeScale =
        std::numeric_limits<Scalar>::quiet_NaN())
{
    const Scalar equationScaled = equationResidual /
        coupledEffectiveEquationTolerance<Scalar>(config, loadResidual);
    const Scalar loadScaled =
        std::abs(loadResidual) / Scalar(config.loadLineTolerance_V);
    const Scalar trialEquationScaled = trialEquationResidual /
        coupledEffectiveEquationTolerance<Scalar>(config, trialLoadResidual);
    const Scalar trialLoadScaled =
        std::abs(trialLoadResidual) / Scalar(config.loadLineTolerance_V);
    if (!std::isfinite(trialEquationScaled) ||
        !std::isfinite(trialLoadScaled)) {
        return false;
    }

    // Independent block envelopes are essential for the very different
    // scales in a high-resistance load line.  The former shared max envelope
    // allowed an O(1 V) circuit residual to authorize an O(1) PDE residual
    // even when the device block had already converged to about 1e-6.
    const Scalar equationEnvelope = Scalar(config.filterEnvelopeFactor) *
        (std::isfinite(anchoredEquationEnvelopeScale)
            ? anchoredEquationEnvelopeScale
            : std::max(Scalar{1}, equationScaled));
    const Scalar loadEnvelope = Scalar(config.filterEnvelopeFactor) *
        (std::isfinite(anchoredLoadEnvelopeScale)
            ? anchoredLoadEnvelopeScale
            : std::max(Scalar{1}, loadScaled));
    if (trialEquationScaled > equationEnvelope ||
        trialLoadScaled > loadEnvelope) {
        return false;
    }

    const Scalar sufficientDecrease = Scalar(config.filterGamma) * alpha;
    const bool equationImproves = trialEquationScaled <=
        (Scalar{1} - sufficientDecrease) * equationScaled;
    const bool loadImproves = trialLoadScaled <=
        (Scalar{1} - sufficientDecrease) * loadScaled;
    return equationImproves || loadImproves;
}

/// Read-only observation of a successfully evaluated line-search trial. This
/// never changes the accept/reject policy; callback failures propagate to caller.
struct CoupledLoadLineTrial {
    int iteration = 0;
    int lineSearch = 0;
    Real alpha = 0.0;
    Real equationResidual = 0.0;
    Eigen::Index equationResidualIndex = -1;
    Real loadResidual_V = 0.0;
    Real merit = 0.0;
    bool accepted = false;
};

struct CoupledLoadLineResult {
    bool converged = false;
    ArclengthState state;
    Real directedCurrent_A_per_um = 0.0;
    Real equationResidualNorm = std::numeric_limits<Real>::infinity();
    Real loadLineResidual_V = std::numeric_limits<Real>::infinity();
    Real effectiveEquationTolerance = 0.0;
    bool inexactConvergenceUsed = false;
    Real merit = std::numeric_limits<Real>::infinity();
    int iterations = 0;
    int lineSearchAttempts = 0;
    std::string failureReason;
    std::string convergenceReason;
    DensityUpdateError updateError;
    struct IterationTrace {
        struct TrialAudit {
            Real alpha = 0.0;
            bool accepted = false;
            VectorXd appliedStateUpdate;
            Real appliedVoltageUpdate_V = 0.0;
            VectorXd predictedDeviceResidual;
            VectorXd actualDeviceResidual;
            Real predictedLoadResidual_V = 0.0;
            Real actualLoadResidual_V = 0.0;
        };
        int iteration = 0;
        Real innerVoltage_V = 0.0;
        Real equationResidualNorm = std::numeric_limits<Real>::infinity();
        Eigen::Index equationResidualIndex = -1;
        Real effectiveEquationTolerance = 0.0;
        Real loadLineResidual_V = std::numeric_limits<Real>::infinity();
        Real merit = std::numeric_limits<Real>::infinity();
        Real proposedVoltageUpdate_V = 0.0;
        Real rawStateUpdateNorm = 0.0;
        Eigen::Index rawStateUpdateIndex = -1;
        Real rawVoltageUpdate_V = 0.0;
        Real limitedStateUpdateNorm = 0.0;
        Real acceptedAlpha = 0.0;
        int bankRoseAttempts = 0;
        std::vector<LineSearchIterationInfo> bankRoseHistory;
        Real reportedAlpha = 0.0;
        Real fullStepMerit = std::numeric_limits<Real>::infinity();
        Real populationEffectiveAlpha = 1.;
        int protectedElectrons = 0, protectedHoles = 0;
        Real bestTrialMerit = std::numeric_limits<Real>::infinity();
        Real bestTrialEquationResidualNorm =
            std::numeric_limits<Real>::infinity();
        Eigen::Index bestTrialEquationResidualIndex = -1;
        Real bestTrialLoadLineResidual_V =
            std::numeric_limits<Real>::infinity();
        bool deviceResidualZeroed = false;
        Real deviceLinearizationResidualNorm =
            std::numeric_limits<Real>::quiet_NaN();
        Real circuitLinearizationResidual =
            std::numeric_limits<Real>::quiet_NaN();
        Real analyticCurrentDirectionalDerivative =
            std::numeric_limits<Real>::quiet_NaN();
        Real finiteDifferenceCurrentDirectionalDerivative =
            std::numeric_limits<Real>::quiet_NaN();
        Real currentDirectionalRelativeError =
            std::numeric_limits<Real>::quiet_NaN();
        Real deviceJvpAnalyticNorm =
            std::numeric_limits<Real>::quiet_NaN();
        Real deviceJvpFiniteDifferenceNorm =
            std::numeric_limits<Real>::quiet_NaN();
        Real deviceJvpErrorNorm =
            std::numeric_limits<Real>::quiet_NaN();
        Real deviceJvpRelativeError =
            std::numeric_limits<Real>::quiet_NaN();
        Eigen::Index deviceJvpErrorIndex = -1;
        Real deviceJvpAnalyticAtError =
            std::numeric_limits<Real>::quiet_NaN();
        Real deviceJvpFiniteDifferenceAtError =
            std::numeric_limits<Real>::quiet_NaN();
        // Populated only by the opt-in audit. Retain actual representable
        // differences, not alpha*delta, to expose writeback rounding losses.
        VectorXd rawStateUpdate;
        VectorXd rawPredictedDeviceResidual;
        Real componentwiseBackwardError = std::numeric_limits<Real>::quiet_NaN();
        std::vector<TrialAudit> trials;
        DensityUpdateError updateError;
        DensityUpdateError candidateUpdateError;
        Real candidateResidualNorm=std::numeric_limits<Real>::quiet_NaN();
        Real candidateLoadResidual_V=std::numeric_limits<Real>::quiet_NaN();
        Real candidateModelRatio=std::numeric_limits<Real>::quiet_NaN();
        bool candidateRejectedByRecovery=false;
        std::string derivativeMode="full";
        std::string derivativeReason;
        std::string bootstrapLinearFailureReason;
        Real linearGateAbsolute = std::numeric_limits<Real>::quiet_NaN();
        Real linearGateAbsoluteTolerance = std::numeric_limits<Real>::quiet_NaN();
        Real linearGateBackward = std::numeric_limits<Real>::quiet_NaN();
        Real linearGateBackwardTolerance = std::numeric_limits<Real>::quiet_NaN();
        bool extendedLinearRefinementUsed = false;
        int extendedLinearRefinementCorrections = 0;
        Real physicalLinearAbsolute = std::numeric_limits<Real>::quiet_NaN();
        Real physicalLinearBackward = std::numeric_limits<Real>::quiet_NaN();
        Real mappedRhsNorm = std::numeric_limits<Real>::quiet_NaN();
        bool modelReportValid = false, modelReportReliable = false;
        Real modelReportBefore = std::numeric_limits<Real>::quiet_NaN();
        Real modelReportPredicted = std::numeric_limits<Real>::quiet_NaN();
        Real modelReportActual = std::numeric_limits<Real>::quiet_NaN();
        Real modelReportRatio = std::numeric_limits<Real>::quiet_NaN();
        bool bootstrapModelRetry = false;
        Real bootstrapModelBefore = std::numeric_limits<Real>::quiet_NaN();
        Real bootstrapModelAfter = std::numeric_limits<Real>::quiet_NaN();
        std::string bootstrapModelFailureReason;
    };
    std::vector<IterationTrace> trace;
    // A rejected optional trial must not become an accepted iteration.
    struct RejectedCorrection {
        std::string failure;
        std::string stop;
        Real mappedRhs = std::numeric_limits<Real>::quiet_NaN();
        Real loadResidual_V = std::numeric_limits<Real>::quiet_NaN();
        Real updateRms = std::numeric_limits<Real>::quiet_NaN();
    };
    std::optional<RejectedCorrection> rejectedCorrection;
    // Explicit caller-owned history; only carry it from an accepted state.
    std::optional<derivative_recovery::DerivativeSwitch> derivativeHistory;
};

/// Coordinate-bound callbacks. The physical contract is supplied by the
/// production coordinate adapter, never by process-wide experimental flags.
struct CoupledLoadLineCallbacks {
    std::function<Real(const ArclengthState&)> canonicalLoadResidual;
    std::function<bool(const ArclengthState&,const VectorXd&,Real,bool,CoupledLoadLineResult::IterationTrace&,std::string&)> validatePhysicalDirection;
    std::function<std::string(const ArclengthState&,const VectorXd&,CoupledLoadLineResult&)> stoppingRule;
    std::function<Real(const VectorXd&)> physicalStepNorm;
};

/// Newton solver for the fully coupled stationary series-resistor system
///
///   F(x, Vin) = 0
///   Vin + R * I(x, Vin) - Vout = 0.
///
/// The device Jacobian is reused through ArclengthSystem. The circuit row is
/// differentiated by directional finite differences of the terminal-current
/// functional, so no dense current-gradient vector is formed.
class CoupledLoadLineNewton {
public:
    using CurrentFunctional = std::function<Real(const VectorXd&, Real)>;

    CoupledLoadLineNewton(ArclengthSystem system,
                          CurrentFunctional current,
                          CoupledLoadLineConfig config,
                          ArclengthScalarFunctional currentLinearization = {},
                          DensityUpdateErrorEvaluator updateErrorEvaluator = {},
                          CoupledLoadLineCallbacks callbacks = {});

    CoupledLoadLineResult solve(const ArclengthState& initial, Real outer, Real resistance,
        const std::function<void(int,const ArclengthState&)>& accepted,
        const std::function<void(const CoupledLoadLineTrial&,const ArclengthState&)>& trial = {}) const {
        return solve(initial,outer,resistance,nullptr,accepted,trial);
    }

    CoupledLoadLineResult solve(const ArclengthState& initial,
                                Real outerVoltage_V,
                                Real resistance_ohm_um,
                                const derivative_recovery::DerivativeSwitch* initialHistory = nullptr,
                                const std::function<void(int, const ArclengthState&)>&
                                    acceptedUpdateObserver = {},
                                const std::function<void(const CoupledLoadLineTrial&,
                                    const ArclengthState&)>& trialObserver = {}) const;

    /// Extrapolate two already-converged load-line points to a requested outer
    /// voltage.  Both terminal currents are reevaluated with the same
    /// functional used by Newton, so no separately supplied outer voltage is
    /// needed for the previous point.
    struct TangentPrediction {
        ArclengthState state;
        bool applied = false;
        std::string reason = "not_attempted";
        Real outerIncrement = 0.0;
        Real alpha = 0.0;
        Real voltageIncrement = 0.0;
        Real stateIncrementInf = 0.0;
        Real deviceResidual = 0.0;
        Real innerPerOuter = 0.0;
    };

    /// Solve [F_x F_V; R I_x c+R I_V] d = [0; delta_U] at the
    /// parent. This is a full-state tangent, not a Newton residual correction.
    /// Returned states are guesses only; solve() must still close both blocks.
    TangentPrediction tangentPredict(const ArclengthState& parent,
                                      Real targetOuter, Real resistance) const;

    ArclengthState secantPredict(const ArclengthState& previous,
                                 const ArclengthState& current,
                                 Real targetOuterVoltage_V,
                                 Real resistance_ohm_um) const;

private:
    derivative_recovery::DerivativeObservation protectedBootstrapObservation(
        const ArclengthState& before,const ArclengthState& candidate,
        const VectorXd& f,const VectorXd& fVoltage,Real load,
        const VectorXd& actual,Real actualLoad,Real resistance,
        const std::function<SparseMatrixd(const VectorXd&,Real)>& selectedJacobian,
        bool fullDerivative=false) const;
    static void requirePositive(Real value, const char* name)
    {
        if (!(value > 0.0) || !std::isfinite(value)) {
            throw std::invalid_argument(
                std::string("CoupledLoadLineNewton: ") + name +
                " must be finite and positive.");
        }
    }

    static std::string diagnosticReal(Real value)
    {
        std::ostringstream stream;
        stream << std::scientific << std::setprecision(9) << value;
        return stream.str();
    }

    Real directionalCurrentDerivative(const ArclengthState& state,
                                       const VectorXd& deltaState,
                                       Real deltaVoltage) const;

    bool solveSchurUpdate(const ArclengthState& state,
                          const VectorXd& f,
                          const VectorXd& fLambda,
                          Real loadResidual,
                          Real resistance,
                          VectorXd& deltaState,
                          Real& deltaVoltage,
                          std::string& failureReason) const;

    VectorXd linearizationCoordinates(const ArclengthState& state) const;

    bool solveDirectBorderedUpdate(const ArclengthState& state,
                                   const VectorXd& f,
                                   const VectorXd& fLambda,
                                   Real loadResidual,
                                   Real resistance,
                                   VectorXd& deltaState,
                                   Real& deltaVoltage,
                                   std::string& failureReason,
                                   const std::function<SparseMatrixd(const VectorXd&,Real)>& selectedJacobian,bool fullDerivative,
                                   std::unique_ptr<LinearSolver>* retainedPardiso,
                                   CoupledLoadLineResult::IterationTrace* report=nullptr) const;

    Real normalizedMerit(Real equationResidual, Real loadResidual) const
    {
        return coupledNormalizedMerit(config_, equationResidual, loadResidual);
    }

    bool residualFilterAccepts(Real equationResidual,
                               Real loadResidual,
                               Real trialEquationResidual,
                               Real trialLoadResidual,
                               Real alpha,
                               Real anchoredEquationEnvelopeScale,
                               Real anchoredLoadEnvelopeScale) const
    {
        return coupledResidualFilterAccepts(
            config_, equationResidual, loadResidual,
            trialEquationResidual, trialLoadResidual, alpha,
            anchoredEquationEnvelopeScale, anchoredLoadEnvelopeScale);
    }

    static Real infinityNorm(const VectorXd& values)
    {
        Real norm = 0.0;
        for (Eigen::Index i = 0; i < values.size(); ++i) {
            const Real magnitude = std::abs(values(i));
            if (!std::isfinite(magnitude))
                return std::numeric_limits<Real>::infinity();
            norm = std::max(norm, magnitude);
        }
        return norm;
    }

    ArclengthSystem system_;
    CurrentFunctional current_;
    CoupledLoadLineConfig config_;
    ArclengthScalarFunctional currentLinearization_;
    DensityUpdateErrorEvaluator updateErrorEvaluator_;
    CoupledLoadLineCallbacks callbacks_;
};

} // namespace vela
