#pragma once

#include "vela/core/ArithmeticPrecision.h"
#include "vela/core/RuntimeLog.h"
#include "vela/numerics/BankRose.h"
#include "vela/simulation/PseudoArclength.h"
#include "vela/simulation/LoadLineResidual.h"
#include "vela/solver/LinearSolver.h"
#include "vela/solver/LinearRefinement.h"
#include "vela/solver/DensityUpdateConvergence.h"
#include "vela/solver/DerivativeRecovery.h"
#include "vela/simulation/BorderedLoadLineSystem.h"

#include <Eigen/SparseLU>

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
                          CoupledLoadLineCallbacks callbacks = {})
        : system_(std::move(system))
        , current_(std::move(current))
        , config_(std::move(config))
        , currentLinearization_(std::move(currentLinearization))
        , updateErrorEvaluator_(std::move(updateErrorEvaluator))
        , callbacks_(std::move(callbacks))
    {
        validateDensityUpdateConvergence(config_.updateConvergence);
        if (config_.bankRose.enabled &&
            (!system_.makeTrial || !system_.equationNorm || system_.automaticDerivativeRecovery ||
             system_.postProtectionDerivativeRecovery || config_.voltageCoefficient != 1.0 ||
             config_.lineSearchMode != "full_step" || config_.dampingFactor != 1.0))
            throw std::invalid_argument("Population Bank-Rose requires the fixed-voltage trial policy");
        if (config_.extendedPrecisionFallback &&
            (config_.linearSolver != "direct_bordered" ||
             std::numeric_limits<long double>::digits <= std::numeric_limits<Real>::digits))
            throw std::invalid_argument("extended precision fallback requires direct_bordered and wider long double");
        if(config_.minimumOriginalCorrections<0 || config_.minimumOriginalCorrections>8 ||
           (config_.minimumOriginalCorrections>0 && config_.linearSolver!="direct_bordered"))
            throw std::invalid_argument("minimum original corrections require direct_bordered and a count in [0,8]");
        if(system_.postProtectionDerivativeRecovery &&
           (system_.automaticDerivativeRecovery || !system_.protectedJacobian ||
            !system_.protectedJacobianInColumns || !system_.makeTrial ||
            config_.linearSolver!="direct_bordered"))
            throw std::invalid_argument("post-protection derivatives require population direct_bordered and cannot use automatic recovery");
        if(system_.automaticDerivativeRecovery && (!system_.bootstrapJacobian ||
            config_.linearSolver!="direct_bordered" || config_.lineSearchMode!="full_step"))
            throw std::invalid_argument("automatic derivative recovery requires bootstrap Jacobian, direct_bordered and full_step");
        if (config_.updateConvergence.mode != "off" && !updateErrorEvaluator_)
            throw std::invalid_argument("coupled update convergence requires a density evaluator");
        if (!system_.residual || !system_.parameterDerivative ||
            !system_.solveJacobian || !current_) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: residual, parameter derivative, Jacobian "
                "solve, and current callbacks are required.");
        }
        if (config_.maxIterations <= 0 || config_.maxLineSearchSteps < 0 ||
            config_.diagnosticMinUpdates < 0 || config_.diagnosticMinUpdates > 3 ||
            config_.diagnosticMinUpdates > config_.maxIterations) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: iteration limits are invalid.");
        }
        if (config_.directRefinementSteps < 0 || config_.directRefinementSteps > 8 ||
            (config_.directRefinementSteps > 0 &&
             config_.linearSolver != "direct_bordered" &&
             config_.linearSolver != "direct_bordered_qr")) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: directRefinementSteps requires an explicit "
                "direct solver and a count in [0,8].");
        }
        requirePositive(config_.equationTolerance, "equationTolerance");
        requirePositive(config_.loadLineTolerance_V, "loadLineTolerance_V");
        requirePositive(config_.currentDirectionalStep, "currentDirectionalStep");
        requirePositive(config_.dampingFactor, "dampingFactor");
        requirePositive(config_.maxVoltageUpdate_V, "maxVoltageUpdate_V");
        if (!std::isfinite(config_.voltageCoefficient)) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: voltageCoefficient must be finite.");
        }
        if (config_.dampingFactor > 1.0) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: dampingFactor must not exceed 1.");
        }
        if (config_.lineSearchMode != "merit" &&
            config_.lineSearchMode != "full_step" &&
            config_.lineSearchMode != "report_only" &&
            config_.lineSearchMode != "residual_filter") {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: lineSearchMode must be 'merit' or "
                "'residual_filter', 'full_step', or 'report_only'.");
        }
        if (config_.linearSolver != "schur" &&
            config_.linearSolver != "direct_bordered" &&
            config_.linearSolver != "direct_bordered_qr" &&
            config_.linearSolver != "auto") {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: linearSolver must be 'schur', "
                "'direct_bordered', 'direct_bordered_qr', or 'auto'.");
        }
        if ((config_.linearSolver == "direct_bordered" ||
             config_.linearSolver == "direct_bordered_qr") &&
            (!system_.jacobian || !currentLinearization_.linearize)) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: direct_bordered requires direct Jacobian "
                "assembly and current-linearization callbacks.");
        }
        requirePositive(config_.filterGamma, "filterGamma");
        requirePositive(config_.filterEnvelopeFactor, "filterEnvelopeFactor");
        if (config_.filterGamma >= 1.0 || config_.filterEnvelopeFactor < 1.0) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: residual-filter controls are invalid.");
        }
        if (config_.inexactDeviceForcingEnabled &&
            (!(config_.inexactDeviceToleranceMax >= config_.equationTolerance) ||
             !std::isfinite(config_.inexactDeviceToleranceMax) ||
             !(config_.inexactLoadActivationRatio > 0.0) ||
             !std::isfinite(config_.inexactLoadActivationRatio))) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: inexact device-forcing controls are invalid.");
        }
    }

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
                                    const ArclengthState&)>& trialObserver = {}) const
    {
        if (initial.x.size() <= 0 || !initial.x.allFinite() ||
            !std::isfinite(initial.lambda)) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: initial state must be finite and non-empty.");
        }
        if (!(resistance_ohm_um > 0.0) || !std::isfinite(resistance_ohm_um) ||
            !std::isfinite(outerVoltage_V)) {
            throw std::invalid_argument(
                "CoupledLoadLineNewton: outer voltage and resistance are invalid.");
        }
        if (config_.bankRose.enabled && initial.lambda != outerVoltage_V)
            throw std::invalid_argument("Population Bank-Rose requires an initial state at the target voltage");

        CoupledLoadLineResult result;
        result.state = initial;
        if(initialHistory && !system_.automaticDerivativeRecovery)
            throw std::invalid_argument("derivative history requires automatic recovery");
        result.derivativeHistory.emplace(initialHistory ? *initialHistory :
            derivative_recovery::DerivativeSwitch{});
        auto& recovery=*result.derivativeHistory;
        Real anchoredEquationEnvelopeScale =
            std::numeric_limits<Real>::quiet_NaN();
        Real anchoredLoadEnvelopeScale =
            std::numeric_limits<Real>::quiet_NaN();
        bool repeatIteration = false;
        derivative_recovery::PostProtectionRecovery postProtection(system_.postProtectionDerivativeRecovery);
        BankRoseDamping bankRose(config_.bankRose);
        std::optional<std::unique_ptr<LinearSolver>> retainedPardiso;
        const char* reuseAnalysis=std::getenv("VELA_BVMETHODS_REUSE_BORDERED_ANALYSIS");
        if (config_.reuseBorderedAnalysis ||
            (config_.bvMethodsEftDefect && reuseAnalysis && std::string_view(reuseAnalysis)=="1"))
            retainedPardiso.emplace();
        for (int iter = 0; iter <= config_.maxIterations; iter += repeatIteration ? 0 : 1) {
            const bool observeAccepted = !repeatIteration;
            repeatIteration = false;
            if (observeAccepted && iter > 0 && acceptedUpdateObserver)
                acceptedUpdateObserver(iter, result.state);
            VectorXd f;
            Real current = std::numeric_limits<Real>::quiet_NaN();
            try {
                f = system_.residual(result.state.x, result.state.lambda);
                current = current_(result.state.x, result.state.lambda);
            } catch (const std::exception& error) {
                result.failureReason =
                    std::string("residual evaluation failed: ") + error.what();
                return result;
            }
            result.equationResidualNorm = system_.equationNorm?system_.equationNorm(f):infinityNorm(f);
            Eigen::Index maxResidualIndex = -1;
            if (f.size() > 0)
                f.cwiseAbs().maxCoeff(&maxResidualIndex);
            result.directedCurrent_A_per_um = current;
            result.loadLineResidual_V = callbacks_.canonicalLoadResidual
                ? callbacks_.canonicalLoadResidual(result.state)
                : LoadLineResidual::evaluate(config_.voltageCoefficient, result.state.lambda,
                    resistance_ohm_um, current, outerVoltage_V).voltage_V;
            result.effectiveEquationTolerance =
                coupledEffectiveEquationTolerance(
                    config_, result.loadLineResidual_V);
            if (iter == 0) {
                anchoredEquationEnvelopeScale = std::max(
                    Real{1.0}, result.equationResidualNorm /
                        result.effectiveEquationTolerance);
                anchoredLoadEnvelopeScale = std::max(
                    Real{1.0}, std::abs(result.loadLineResidual_V) /
                        config_.loadLineTolerance_V);
            }
            result.merit = normalizedMerit(
                result.equationResidualNorm, result.loadLineResidual_V);
            result.iterations = iter;
            result.trace.push_back({
                iter,
                result.state.lambda,
                result.equationResidualNorm,
                maxResidualIndex,
                result.effectiveEquationTolerance,
                result.loadLineResidual_V,
                result.merit});
            if (!std::isfinite(result.merit)) {
                result.failureReason = "non-finite coupled residual";
                return result;
            }
            result.trace.back().updateError = result.updateError;
            result.trace.back().derivativeMode=system_.automaticDerivativeRecovery
                ?derivative_recovery::derivativeModeName(recovery.mode()):"full";
            result.trace.back().derivativeReason=system_.automaticDerivativeRecovery
                ?recovery.reason:"configured_full_derivatives";
            // The residual branch belongs to the complete bordered system.
            // A report-only *additional* load gate must not remove its only excitation.
            const bool residualConverged = result.equationResidualNorm <=
                result.effectiveEquationTolerance &&
                std::abs(result.loadLineResidual_V) <= config_.loadLineTolerance_V;
            const bool updateConverged = config_.updateConvergence.mode == "enforce" &&
                result.updateError.valid && result.updateError.rms < 1.;
            const bool joint=config_.updateConvergence.mode=="enforce_joint";
            const bool zeroAnchor=iter==0&&outerVoltage_V==0.&&initial.lambda==0.;
            const bool stopping=joint?residualConverged&&(zeroAnchor||
                (result.updateError.valid&&result.updateError.rms<1.)):(residualConverged||updateConverged);
            const bool loadAccepted = std::isfinite(result.loadLineResidual_V) &&
                (!config_.enforceLoadLineConvergence ||
                 std::abs(result.loadLineResidual_V) <= config_.loadLineTolerance_V);
            if(iter >= config_.diagnosticMinUpdates && callbacks_.stoppingRule) {
                const auto reason=callbacks_.stoppingRule(result.state,f,result);
                if (!reason.empty() && loadAccepted) {
                    result.converged = true;
                    result.convergenceReason = reason;
                    return result;
                }
            }
            if (iter >= config_.diagnosticMinUpdates && !callbacks_.stoppingRule && stopping && loadAccepted &&
                (!system_.convergenceSatisfied || system_.convergenceSatisfied(result.state.x,result.state.lambda))) {
                result.inexactConvergenceUsed =
                    residualConverged && result.equationResidualNorm > config_.equationTolerance;
                result.converged = true;
                result.convergenceReason = joint?"coupled_residual_and_density_update":
                    (residualConverged ? "coupled_residuals" : "coupled_density_update");
                return result;
            }
            if (iter == config_.maxIterations)
                break;

            bool fullDerivative=system_.postProtectionDerivativeRecovery ? !postProtection.omitForLinearization() :
                (!system_.automaticDerivativeRecovery || recovery.requestFull(
                    residualConverged && loadAccepted));
            result.trace.back().derivativeMode=system_.automaticDerivativeRecovery
                ?derivative_recovery::derivativeModeName(recovery.mode()):"full";
            result.trace.back().derivativeReason=system_.automaticDerivativeRecovery?recovery.reason:"configured_full_derivatives";
            if(system_.postProtectionDerivativeRecovery) {
                result.trace.back().derivativeMode=fullDerivative?"full":"post_protection_omitted";
                result.trace.back().derivativeReason=fullDerivative?"full_entry_or_unprotected_writeback":"previous_writeback_population_protected";
            }
            auto selectedJacobian=fullDerivative?system_.jacobian:
                (system_.postProtectionDerivativeRecovery?system_.protectedJacobian:system_.bootstrapJacobian);

            VectorXd fLambda;
            try {
                fLambda = system_.parameterDerivative(
                    result.state.x, result.state.lambda);
            } catch (const std::exception& error) {
                result.failureReason =
                    std::string("parameter derivative failed: ") + error.what();
                return result;
            }
            VectorXd deltaState;
            Real deltaVoltage = 0.0;
            bool updateSolved = false;
            const bool zeroDeviceResidual =
                config_.zeroConvergedDeviceResidual &&
                result.equationResidualNorm <=
                    coupledLinearizedDeviceTolerance(
                        config_, result.loadLineResidual_V);
            result.trace.back().deviceResidualZeroed = zeroDeviceResidual;
            const VectorXd linearizedDeviceResidual =
                zeroDeviceResidual
                ? VectorXd::Zero(f.size())
                : f;
            const bool canSolveDirect = system_.jacobian &&
                currentLinearization_.linearize;
            if (config_.linearSolver == "direct_bordered" ||
                config_.linearSolver == "direct_bordered_qr" ||
                (config_.linearSolver == "auto" && canSolveDirect)) {
                updateSolved = solveDirectBorderedUpdate(
                    result.state,
                    linearizedDeviceResidual,
                    fLambda, result.loadLineResidual_V,
                    resistance_ohm_um, deltaState, deltaVoltage,
                    result.failureReason,selectedJacobian,fullDerivative,retainedPardiso?&*retainedPardiso:nullptr,
                    config_.reportModelQuality?&result.trace.back():nullptr);
                if (!updateSolved && system_.automaticDerivativeRecovery && !fullDerivative &&
                    recovery.probeAfterBootstrapLinearFailure()) {
                    auto& trace=result.trace.back();
                    trace.bootstrapLinearFailureReason=result.failureReason.empty()
                        ? "bootstrap bordered Jacobian solve failed" : result.failureReason;
                    // Retry without an update, predictor, limiter or outer-step change.
                    fullDerivative=true;selectedJacobian=system_.jacobian;
                    trace.derivativeMode=derivative_recovery::derivativeModeName(recovery.mode());
                    trace.derivativeReason=recovery.reason;
                    result.failureReason.clear();
                    updateSolved=solveDirectBorderedUpdate(result.state,
                        linearizedDeviceResidual,fLambda,result.loadLineResidual_V,
                        resistance_ohm_um,deltaState,deltaVoltage,
                        result.failureReason,selectedJacobian,true,retainedPardiso?&*retainedPardiso:nullptr,
                        config_.reportModelQuality?&result.trace.back():nullptr);
                    if(!updateSolved) {
                        result.failureReason="bootstrap linear solve failed: "+trace.bootstrapLinearFailureReason+
                            "; full Jacobian retry failed: "+result.failureReason;
                        return result;
                    }
                }
                if (!updateSolved &&
                    (config_.linearSolver == "direct_bordered" ||
                     config_.linearSolver == "direct_bordered_qr" ||
                     LinearSolver::selectedBackend() == "pardiso_mkl")) {
                    if (result.failureReason.empty()) {
                        result.failureReason =
                            "direct bordered coupled Jacobian solve failed";
                    }
                    if(system_.automaticDerivativeRecovery && fullDerivative) {
                        recovery.fullCandidate({});result.failureReason.clear();continue;
                    }
                    return result;
                }
            }
            if (!updateSolved) {
                updateSolved = solveSchurUpdate(
                    result.state, linearizedDeviceResidual, fLambda,
                    result.loadLineResidual_V,
                    resistance_ohm_um, deltaState, deltaVoltage,
                    result.failureReason);
            }
            if (!updateSolved)
                return result;
            if(callbacks_.validatePhysicalDirection) {
                try {
                    if(!callbacks_.validatePhysicalDirection(result.state,deltaState,deltaVoltage,
                        fullDerivative,result.trace.back(),result.failureReason))return result;
                } catch(const std::exception& e) {
                    result.failureReason=std::string("physical direction audit failed: ")+e.what();return result;
                }
            }
            if (!deltaState.allFinite() || !std::isfinite(deltaVoltage)) {
                result.failureReason = "non-finite coupled Newton update";
                return result;
            }
            SparseMatrixd auditJacobian;
            ArclengthScalarLinearization auditCurrent;
            bool hasAuditLinearization = false;
            if (config_.linearizationAuditEnabled && system_.jacobian &&
                currentLinearization_.linearize) {
                try {
                    const SparseMatrixd jacobian =
                        selectedJacobian(result.state.x, result.state.lambda);
                    const ArclengthScalarLinearization currentLinearization =
                        currentLinearization_.linearize(
                            result.state.x, result.state.lambda);
                    auditJacobian = jacobian;
                    auditCurrent = currentLinearization;
                    hasAuditLinearization = true;
                    result.trace.back().rawStateUpdate = deltaState;
                    result.trace.back().rawPredictedDeviceResidual =
                        f + jacobian * deltaState + fLambda * deltaVoltage;
                    // Evaluate the original, unscaled system in vela::ArithmeticReal.
                    // This is a diagnostic, never an acceptance override.
                    std::vector<vela::ArithmeticReal> sums(f.size()), denominators(f.size());
                    for (Eigen::Index i = 0; i < f.size(); ++i) {
                        const vela::ArithmeticReal term = static_cast<vela::ArithmeticReal>(fLambda(i)) * deltaVoltage;
                        sums[i] = static_cast<vela::ArithmeticReal>(linearizedDeviceResidual(i)) + term;
                        denominators[i] = std::abs(static_cast<vela::ArithmeticReal>(linearizedDeviceResidual(i))) + std::abs(term);
                    }
                    for (int k = 0; k < jacobian.outerSize(); ++k)
                        for (SparseMatrixd::InnerIterator e(jacobian, k); e; ++e) {
                            const vela::ArithmeticReal term = static_cast<vela::ArithmeticReal>(e.value()) * deltaState(e.col());
                            sums[e.row()] += term;
                            denominators[e.row()] += std::abs(term);
                        }
                    vela::ArithmeticReal error = 0;
                    for (Eigen::Index i = 0; i < f.size(); ++i)
                        if (denominators[i] > 0)
                            error = std::max(error, std::abs(sums[i]) / denominators[i]);
                    const vela::ArithmeticReal voltageTerm =
                        (static_cast<vela::ArithmeticReal>(config_.voltageCoefficient) +
                         static_cast<vela::ArithmeticReal>(resistance_ohm_um) * currentLinearization.parameterDerivative) * deltaVoltage;
                    vela::ArithmeticReal loadSum = result.loadLineResidual_V + voltageTerm;
                    vela::ArithmeticReal loadDenom = std::abs(static_cast<vela::ArithmeticReal>(result.loadLineResidual_V)) + std::abs(voltageTerm);
                    for (Eigen::Index i = 0; i < deltaState.size(); ++i) {
                        const vela::ArithmeticReal term = static_cast<vela::ArithmeticReal>(resistance_ohm_um) *
                            currentLinearization.stateDerivative(i) * deltaState(i);
                        loadSum += term;
                        loadDenom += std::abs(term);
                    }
                    if (loadDenom > 0) error = std::max(error, std::abs(loadSum) / loadDenom);
                    result.trace.back().componentwiseBackwardError = static_cast<Real>(error);
                    const VectorXd deviceLinearizationResidual =
                        jacobian * deltaState + fLambda * deltaVoltage +
                        linearizedDeviceResidual;
                    const VectorXd analyticDeviceJvp =
                        jacobian * deltaState + fLambda * deltaVoltage;
                    const Real directionMagnitude = std::max(
                        infinityNorm(deltaState), std::abs(deltaVoltage));
                    VectorXd finiteDifferenceDeviceJvp =
                        VectorXd::Zero(analyticDeviceJvp.size());
                    if (directionMagnitude > 0.0) {
                        const Real epsilon =
                            config_.currentDirectionalStep / directionMagnitude;
                        const VectorXd fPlus = system_.residual(
                            result.state.x + epsilon * deltaState,
                            result.state.lambda + epsilon * deltaVoltage);
                        const VectorXd fMinus = system_.residual(
                            result.state.x - epsilon * deltaState,
                            result.state.lambda - epsilon * deltaVoltage);
                        finiteDifferenceDeviceJvp =
                            (fPlus - fMinus) / (2.0 * epsilon);
                    }
                    const Real analyticCurrentDirectional =
                        currentLinearization.stateDerivative.dot(deltaState) +
                        currentLinearization.parameterDerivative * deltaVoltage;
                    const Real finiteDifferenceCurrentDirectional =
                        directionalCurrentDerivative(
                            result.state, deltaState, deltaVoltage);
                    result.trace.back().deviceLinearizationResidualNorm =
                        infinityNorm(deviceLinearizationResidual);
                    result.trace.back().circuitLinearizationResidual =
                        result.loadLineResidual_V +
                        config_.voltageCoefficient * deltaVoltage +
                        resistance_ohm_um * analyticCurrentDirectional;
                    result.trace.back().analyticCurrentDirectionalDerivative =
                        analyticCurrentDirectional;
                    result.trace.back().finiteDifferenceCurrentDirectionalDerivative =
                        finiteDifferenceCurrentDirectional;
                    result.trace.back().currentDirectionalRelativeError =
                        std::abs(
                            analyticCurrentDirectional -
                            finiteDifferenceCurrentDirectional) /
                        std::max(
                            {std::abs(analyticCurrentDirectional),
                             std::abs(finiteDifferenceCurrentDirectional),
                             Real{1.0e-30}});
                    result.trace.back().deviceJvpAnalyticNorm =
                        infinityNorm(analyticDeviceJvp);
                    result.trace.back().deviceJvpFiniteDifferenceNorm =
                        infinityNorm(finiteDifferenceDeviceJvp);
                    result.trace.back().deviceJvpErrorNorm = infinityNorm(
                        analyticDeviceJvp - finiteDifferenceDeviceJvp);
                    const VectorXd deviceJvpError =
                        analyticDeviceJvp - finiteDifferenceDeviceJvp;
                    Eigen::Index deviceJvpErrorIndex = -1;
                    if (deviceJvpError.size() > 0)
                        deviceJvpError.cwiseAbs().maxCoeff(
                            &deviceJvpErrorIndex);
                    result.trace.back().deviceJvpErrorIndex =
                        deviceJvpErrorIndex;
                    if (deviceJvpErrorIndex >= 0) {
                        result.trace.back().deviceJvpAnalyticAtError =
                            analyticDeviceJvp(deviceJvpErrorIndex);
                        result.trace.back().deviceJvpFiniteDifferenceAtError =
                            finiteDifferenceDeviceJvp(deviceJvpErrorIndex);
                    }
                    result.trace.back().deviceJvpRelativeError =
                        result.trace.back().deviceJvpErrorNorm /
                        std::max(
                            {result.trace.back().deviceJvpAnalyticNorm,
                             result.trace.back().deviceJvpFiniteDifferenceNorm,
                             Real{1.0e-30}});
                } catch (const std::exception&) {
                    // The audit is diagnostic-only and must not change the
                    // nonlinear solver's accept/reject behavior.
                }
            }
            Eigen::Index rawStateUpdateIndex = -1;
            result.trace.back().rawStateUpdateNorm =
                deltaState.cwiseAbs().maxCoeff(&rawStateUpdateIndex);
            result.trace.back().rawStateUpdateIndex = rawStateUpdateIndex;
            result.trace.back().rawVoltageUpdate_V = deltaVoltage;
            if(system_.makeTrial)result.trace.back().rawStateUpdate=deltaState;
            VectorXd rawMetricDirection;
            const Real rawMetricVoltageDirection = deltaVoltage;
            if (config_.updateConvergence.mode != "off") rawMetricDirection = deltaState;
            if (config_.applyVoltageUpdateLimit &&
                std::abs(deltaVoltage) > config_.maxVoltageUpdate_V) {
                const Real scale =
                    config_.maxVoltageUpdate_V / std::abs(deltaVoltage);
                deltaState *= scale;
                deltaVoltage *= scale;
            }
            if (config_.applyDeviceUpdateLimit && system_.limitUpdate)
                system_.limitUpdate(result.state.x, deltaState, deltaVoltage);
            result.trace.back().limitedStateUpdateNorm = callbacks_.physicalStepNorm ? callbacks_.physicalStepNorm(deltaState) : infinityNorm(deltaState);
            result.trace.back().proposedVoltageUpdate_V = deltaVoltage;

            if (config_.bankRose.enabled) {
                ArclengthTrial candidate;
                auto search = bankRose.search(
                    iter + 1, result.state.x, deltaState, f,
                    [&](const VectorXd& x) { return system_.residual(x, candidate.state.lambda); },
                    [&](const VectorXd&, const VectorXd&) {
                        return std::isfinite(candidate.state.lambda) &&
                            std::abs(candidate.state.lambda - outerVoltage_V) <= config_.loadLineTolerance_V;
                    },
                    system_.equationNorm,
                    [&](const VectorXd&, const VectorXd&, Real alpha) {
                        candidate = system_.makeTrial(result.state, deltaState, deltaVoltage, alpha);
                        return candidate.state.x;
                    },
                    config_.recordBankRoseHistory);
                auto& trace = result.trace.back();
                trace.bankRoseAttempts = search.attempts;
                trace.bankRoseHistory = std::move(search.history);
                result.lineSearchAttempts += search.attempts;
                if (!search.accepted) {
                    result.failureReason = search.failureReason;
                    return result;
                }
                if (config_.updateConvergence.mode != "off") {
                    try {
                        result.updateError = updateErrorEvaluator_(result.state.x, rawMetricDirection,
                            candidate.state.x, candidate.state.lambda, rawMetricVoltageDirection);
                    } catch (const std::exception&) {
                        result.updateError = {};
                    }
                }
                trace.acceptedAlpha = search.damping;
                trace.populationEffectiveAlpha = candidate.effectiveAlpha;
                trace.protectedElectrons = candidate.protectedElectrons;
                trace.protectedHoles = candidate.protectedHoles;
                result.state = std::move(candidate.state);
                postProtection.acceptWrite(trace.protectedElectrons > 0 || trace.protectedHoles > 0);
                continue;
            }

            bool accepted = false;
            const bool reportOnly = config_.lineSearchMode == "report_only";
            const bool fullStepMode = reportOnly || config_.lineSearchMode == "full_step";
            ArclengthState fullStep;
            VectorXd fullStepResidual;
            Real fullStepLoad = std::numeric_limits<Real>::quiet_NaN();
            bool fullStepValid = false;
            Real alpha = fullStepMode ? 1.0 : config_.dampingFactor;
            for (int lineSearch = 0;
                 lineSearch <= config_.maxLineSearchSteps;
                 ++lineSearch) {
                ++result.lineSearchAttempts;
                ArclengthState trial;
                trial.lambda = result.state.lambda + alpha * deltaVoltage;
                CoupledLoadLineTrial observation;
                bool evaluated = false;
                try {
                    if(system_.makeTrial) {
                        const auto candidate=system_.makeTrial(result.state,deltaState,deltaVoltage,alpha);
                        trial=candidate.state;
                        result.trace.back().populationEffectiveAlpha=candidate.effectiveAlpha;
                        result.trace.back().protectedElectrons=candidate.protectedElectrons;
                        result.trace.back().protectedHoles=candidate.protectedHoles;
                    }
                    else {
                    trial.x = system_.trialState
                        ? system_.trialState(result.state.x, deltaState, alpha)
                        : VectorXd(result.state.x + alpha * deltaState);
                    }
                    const VectorXd trialF =
                        system_.residual(trial.x, trial.lambda);
                    const Real trialCurrent = current_(trial.x, trial.lambda);
                    const Real trialLoadResidual = callbacks_.canonicalLoadResidual
                        ? callbacks_.canonicalLoadResidual(trial)
                        : LoadLineResidual::evaluate(config_.voltageCoefficient,trial.lambda,
                            resistance_ohm_um,trialCurrent,outerVoltage_V).voltage_V;
                    const Real trialEquationResidual = system_.equationNorm?system_.equationNorm(trialF):infinityNorm(trialF);
                    const Real trialMerit = normalizedMerit(trialEquationResidual, trialLoadResidual);
                    if (fullStepMode && lineSearch == 0) {
                        result.trace.back().fullStepMerit = trialMerit;
                        fullStepResidual = trialF;
                        fullStepLoad = trialLoadResidual;
                        fullStepValid = trial.x.allFinite() &&
                            std::isfinite(trial.lambda) && trialF.allFinite() &&
                            std::isfinite(trialMerit);
                        if (!fullStepValid) break;
                        fullStep = trial;
                    }
                    if (trialMerit < result.trace.back().bestTrialMerit) {
                        Eigen::Index trialResidualIndex = -1;
                        if (trialF.size() > 0)
                            trialF.cwiseAbs().maxCoeff(&trialResidualIndex);
                        result.trace.back().bestTrialMerit = trialMerit;
                        result.trace.back().bestTrialEquationResidualNorm =
                            trialEquationResidual;
                        result.trace.back().bestTrialEquationResidualIndex =
                            trialResidualIndex;
                        result.trace.back().bestTrialLoadLineResidual_V =
                            trialLoadResidual;
                    }
                    const bool filterAccepted =
                        config_.lineSearchMode == "residual_filter" &&
                        residualFilterAccepts(
                            result.equationResidualNorm,
                            result.loadLineResidual_V,
                            trialEquationResidual,
                            trialLoadResidual,
                            alpha,
                            anchoredEquationEnvelopeScale,
                            anchoredLoadEnvelopeScale);
                    const bool acceptedByPolicy =
                        config_.lineSearchMode == "residual_filter"
                        ? filterAccepted
                        : trialMerit < result.merit;
                    observation.iteration = iter;
                    observation.lineSearch = lineSearch;
                    observation.alpha = alpha;
                    observation.equationResidual = trialEquationResidual;
                    if (trialF.size() > 0)
                        trialF.cwiseAbs().maxCoeff(&observation.equationResidualIndex);
                    observation.loadResidual_V = trialLoadResidual;
                    observation.merit = trialMerit;
                    observation.accepted = std::isfinite(trialMerit) && acceptedByPolicy;
                    evaluated = true;
                    if (hasAuditLinearization) {
                        try {
                            CoupledLoadLineResult::IterationTrace::TrialAudit audit;
                            audit.alpha = alpha;
                            audit.accepted = std::isfinite(trialMerit) &&
                                (fullStepMode ? lineSearch == 0 : acceptedByPolicy);
                            audit.appliedStateUpdate = trial.x - result.state.x;
                            audit.appliedVoltageUpdate_V = trial.lambda - result.state.lambda;
                            audit.predictedDeviceResidual = f + auditJacobian * audit.appliedStateUpdate +
                                fLambda * audit.appliedVoltageUpdate_V;
                            audit.actualDeviceResidual = trialF;
                            audit.predictedLoadResidual_V = result.loadLineResidual_V +
                                config_.voltageCoefficient * audit.appliedVoltageUpdate_V + resistance_ohm_um *
                                (auditCurrent.stateDerivative.dot(audit.appliedStateUpdate) +
                                 auditCurrent.parameterDerivative * audit.appliedVoltageUpdate_V);
                            audit.actualLoadResidual_V = trialLoadResidual;
                            result.trace.back().trials.push_back(std::move(audit));
                        } catch (const std::exception&) {
                            // Audit allocation must not reject a valid trial.
                        }
                    }
                    if (observation.accepted)
                        result.trace.back().reportedAlpha = alpha;
                } catch (const std::exception&) {
                    if (fullStepMode && lineSearch == 0) break;
                    // Backtracking will try a smaller finite state.
                }
                // Do not swallow observer/export errors as numerical rejections.
                if (evaluated && trialObserver) trialObserver(observation, trial);
                if (evaluated && fullStepMode &&
                    (observation.accepted || !reportOnly)) break;
                if (evaluated && observation.accepted) {
                    if (config_.updateConvergence.mode != "off") {
                        try {
                            result.updateError = updateErrorEvaluator_(result.state.x,
                                rawMetricDirection, trial.x, trial.lambda, rawMetricVoltageDirection);
                        } catch (const std::exception&) {
                            // Invalid reports never authorize update-based convergence.
                            result.updateError = {};
                        }
                    }
                    result.state = std::move(trial);
                    result.trace.back().acceptedAlpha = alpha;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if (fullStepMode && fullStepValid) {
                // Evaluate once, against the actual protected candidate. A rejected
                // candidate report is diagnostic only and never authorizes stopping.
                DensityUpdateError candidateError;
                if(config_.updateConvergence.mode!="off") {
                    try { candidateError=updateErrorEvaluator_(result.state.x,
                        rawMetricDirection,fullStep.x,fullStep.lambda,rawMetricVoltageDirection); }
                    catch(const std::exception&) { candidateError={}; }
                }
                result.trace.back().candidateUpdateError=candidateError;
                if(config_.reportModelQuality) {
                    // Independent observation; diagnostic failure cannot reject or apply a step.
                    auto& trace=result.trace.back();
                    try {
                        const auto observation=protectedBootstrapObservation(result.state,fullStep,f,fLambda,
                            result.loadLineResidual_V,fullStepResidual,fullStepLoad,resistance_ohm_um,
                            selectedJacobian,fullDerivative);
                        const auto quality=derivative_recovery::derivativeQuality(observation,.1);
                        trace.modelReportBefore=observation.before;
                        trace.modelReportPredicted=observation.modelAfter;
                        trace.modelReportActual=observation.after;
                        trace.modelReportValid=observation.valid;
                        trace.modelReportReliable=quality.reliable;
                        if(quality.reliable)trace.modelReportRatio=quality.ratio;
                    } catch(const std::exception&) { /* report unavailable, numerical policy unchanged */ }
                }
                if(system_.automaticDerivativeRecovery && !fullDerivative && config_.bootstrapModelGuardEnabled) {
                    auto& trace=result.trace.back();
                    bool needsReview=true;
                    try {
                        const auto observation=protectedBootstrapObservation(result.state,fullStep,f,fLambda,
                            result.loadLineResidual_V,fullStepResidual,fullStepLoad,resistance_ohm_um,selectedJacobian);
                        trace.bootstrapModelBefore=observation.before;
                        trace.bootstrapModelAfter=observation.modelAfter;
                        trace.candidateResidualNorm=system_.equationNorm?system_.equationNorm(fullStepResidual):infinityNorm(fullStepResidual);
                        trace.candidateLoadResidual_V=fullStepLoad;
                        const auto quality=derivative_recovery::derivativeQuality(observation,.1);
                        if(quality.reliable)trace.candidateModelRatio=quality.ratio;
                        // An already feasible residual must still pass the original RMS gate.
                        // Else a non-decreasing/noise-level prediction needs a same-state full probe.
                        needsReview=!observation.physicalGates && !quality.reliable;
                        if(needsReview)trace.bootstrapModelFailureReason="protected_bootstrap_prediction_not_decreasing";
                    } catch(const std::exception& error) {
                        trace.bootstrapModelFailureReason=std::string("bootstrap_model_evaluation_failed: ")+error.what();
                    }
                    if(needsReview) {
                        trace.candidateRejectedByRecovery=true;result.updateError={};
                        if(recovery.probeAfterBootstrapModelFailure()) {
                            trace.bootstrapModelRetry=true;trace.derivativeReason=recovery.reason;
                            repeatIteration=true;continue;
                        }
                        result.failureReason="protected bootstrap prediction did not decrease after same-state full review";
                        return result;
                    }
                }
                if(system_.automaticDerivativeRecovery && fullDerivative) {
                    const auto coordinates=linearizationCoordinates(result.state);
                    const bool relative=(coordinates.array()!=1.).any();
                    const auto j=relative?system_.jacobianInColumns(result.state.x,result.state.lambda,coordinates.head(result.state.x.size())):
                        selectedJacobian(result.state.x,result.state.lambda);
                    const auto port=relative?currentLinearization_.linearizeInColumns(result.state.x,result.state.lambda,coordinates.head(result.state.x.size())):
                        currentLinearization_.linearize(result.state.x,result.state.lambda);
                    const VectorXd applied=(fullStep.x-result.state.x).cwiseQuotient(coordinates.head(result.state.x.size()));
                    const Real dv=fullStep.lambda-result.state.lambda;
                    const VectorXd model=f+j*applied+fLambda*dv;
                    const VectorXd actual=system_.residual(fullStep.x,fullStep.lambda);
                    const Real actualLoad=callbacks_.canonicalLoadResidual ? callbacks_.canonicalLoadResidual(fullStep) :
                        LoadLineResidual::evaluate(config_.voltageCoefficient,fullStep.lambda,resistance_ohm_um,
                            current_(fullStep.x,fullStep.lambda),outerVoltage_V).voltage_V;
                    const Real modelLoad=result.loadLineResidual_V+config_.voltageCoefficient*dv+
                        resistance_ohm_um*(port.stateDerivative.dot(applied)+port.parameterDerivative*dv);
                    const auto phi=[&](const VectorXd& r,Real load) {
                        return .5*(r.squaredNorm()/(config_.equationTolerance*config_.equationTolerance)+
                            std::pow(load/config_.loadLineTolerance_V,2));
                    };
                    derivative_recovery::DerivativeObservation observation;
                    observation.valid=actual.allFinite()&&std::isfinite(actualLoad);
                    observation.physicalGates=infinityNorm(actual)<=coupledEffectiveEquationTolerance(config_,actualLoad) &&
                        std::isfinite(actualLoad) &&
                            std::abs(actualLoad)<=config_.loadLineTolerance_V &&
                        (!system_.convergenceSatisfied||system_.convergenceSatisfied(fullStep.x,fullStep.lambda));
                    observation.before=phi(f,result.loadLineResidual_V);
                    observation.after=phi(actual,actualLoad);observation.modelAfter=phi(model,modelLoad);
                    result.trace.back().candidateResidualNorm=system_.equationNorm?system_.equationNorm(actual):infinityNorm(actual);
                    result.trace.back().candidateLoadResidual_V=actualLoad;
                    result.trace.back().candidateModelRatio=derivative_recovery::derivativeQuality(observation,.1).ratio;
                    if(!recovery.fullCandidate(observation)) {
                        result.trace.back().candidateRejectedByRecovery=true;
                        result.trace.back().derivativeReason=recovery.reason;result.updateError={};continue;
                    }
                }
                result.updateError=candidateError;
                result.state = std::move(fullStep);
                result.trace.back().acceptedAlpha = 1.0;
                accepted = true;
                if(system_.automaticDerivativeRecovery && !fullDerivative)recovery.bootstrapApplied();
            }
            if (!accepted) {
                if(system_.automaticDerivativeRecovery && fullDerivative) {
                    recovery.fullCandidate({});result.updateError={};continue;
                }
                const auto& trace = result.trace.back();
                result.failureReason =
                    std::string(fullStepMode ? "coupled full step invalid; proposed_delta_inner_V=" :
                    "coupled line search rejected update; proposed_delta_inner_V=") +
                    diagnosticReal(trace.proposedVoltageUpdate_V) +
                    "; best_trial_equation_residual=" +
                    diagnosticReal(trace.bestTrialEquationResidualNorm) +
                    "; best_trial_equation_residual_index=" +
                    std::to_string(trace.bestTrialEquationResidualIndex) +
                    "; best_trial_load_residual_V=" +
                    diagnosticReal(trace.bestTrialLoadLineResidual_V) +
                    "; best_trial_merit=" +
                    diagnosticReal(trace.bestTrialMerit) +
                    "; raw_state_update_inf=" +
                    diagnosticReal(trace.rawStateUpdateNorm) +
                    "; raw_state_update_index=" +
                    std::to_string(trace.rawStateUpdateIndex) +
                    "; raw_delta_inner_V=" +
                    diagnosticReal(trace.rawVoltageUpdate_V) +
                    "; limited_state_update_inf=" +
                    diagnosticReal(trace.limitedStateUpdateNorm);
                return result;
            }
            // A rejected candidate must not change the next linearization.
            // Only the accepted trial's actual protected writeback controls it,
            // including when the caller explicitly uses a line search.
            postProtection.acceptWrite(
                result.trace.back().protectedElectrons > 0 || result.trace.back().protectedHoles > 0);
            if(system_.automaticDerivativeRecovery)recovery.stateAdvanced();
        }
        result.failureReason = "coupled Newton iteration budget exhausted";
        return result;
    }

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
                                      Real targetOuter, Real resistance) const
    {
        TangentPrediction result;
        result.state = parent;
        result.reason = "invalid_input";
        if (parent.x.size() == 0 || !parent.x.allFinite() ||
            !std::isfinite(parent.lambda) || !std::isfinite(targetOuter) ||
            !std::isfinite(resistance) || resistance <= 0.0)
            return result;
        try {
            const Real parentResidual = infinityNorm(system_.residual(parent.x, parent.lambda));
            result.deviceResidual = parentResidual;
            result.reason = "parent_outside_device_tolerance";
            if (!std::isfinite(parentResidual) || parentResidual > config_.equationTolerance)
                return result;
            const Real parentOuter = config_.voltageCoefficient * parent.lambda +
                resistance * current_(parent.x, parent.lambda);
            const Real du = targetOuter - parentOuter;
            result.outerIncrement = du;
            result.reason = "zero_or_invalid_supply_increment";
            if (!std::isfinite(du) || std::abs(du) <= config_.loadLineTolerance_V)
                return result;
            VectorXd dx;
            Real dv = 0.0;
            std::string failure;
            // Always use the complete bordered system: the device-only
            // Jacobian can be singular on a perfectly regular load-line branch.
            if (!solveDirectBorderedUpdate(parent, VectorXd::Zero(parent.x.size()),
                    system_.parameterDerivative(parent.x, parent.lambda), -du,
                    resistance, dx, dv, failure, system_.jacobian, true, nullptr)) {
                result.reason = "linear_solve_failed: " + failure;
                return result;
            }
            result.innerPerOuter = dv / du;
            if (std::abs(dv) > config_.maxVoltageUpdate_V) {
                const Real scale = config_.maxVoltageUpdate_V / std::abs(dv);
                dx *= scale;
                dv *= scale;
            }
            if (system_.limitUpdate)
                system_.limitUpdate(parent.x, dx, dv);
            const Real initialMerit = std::max(parentResidual / config_.equationTolerance,
                std::abs(du) / config_.loadLineTolerance_V);
            result.reason = "no_improving_predictor";
            for (int trial = 0; trial < config_.maxLineSearchSteps; ++trial) {
                const Real alpha = std::ldexp(1.0, -trial);
                ArclengthState guess{parent.x + alpha * dx, parent.lambda + alpha * dv};
                if (!guess.x.allFinite() || !std::isfinite(guess.lambda))
                    continue;
                const Real residual = infinityNorm(system_.residual(guess.x, guess.lambda));
                const Real load = config_.voltageCoefficient * guess.lambda +
                    resistance * current_(guess.x, guess.lambda) - targetOuter;
                const Real merit = std::max(residual / config_.equationTolerance,
                    std::abs(load) / config_.loadLineTolerance_V);
                if (std::isfinite(residual) && std::isfinite(load) && merit < initialMerit) {
                    result.applied = true;
                    result.reason = "tangent_applied";
                    result.state = std::move(guess);
                    result.alpha = alpha;
                    result.voltageIncrement = result.state.lambda - parent.lambda;
                    result.stateIncrementInf = infinityNorm(result.state.x - parent.x);
                    result.deviceResidual = residual;
                    return result;
                }
            }
        } catch (const std::exception& error) {
            result.reason = std::string("predictor_exception: ") + error.what();
        }
        return result;
    }

    ArclengthState secantPredict(const ArclengthState& previous,
                                 const ArclengthState& current,
                                 Real targetOuterVoltage_V,
                                 Real resistance_ohm_um) const
    {
        ArclengthState predicted = current;
        if (previous.x.size() != current.x.size() || current.x.size() <= 0)
            return predicted;
        const Real previousOuter = config_.voltageCoefficient * previous.lambda +
            resistance_ohm_um *
            current_(previous.x, previous.lambda);
        const Real currentOuter = config_.voltageCoefficient * current.lambda +
            resistance_ohm_um *
            current_(current.x, current.lambda);
        const Real outerDifference = currentOuter - previousOuter;
        if (!std::isfinite(previousOuter) || !std::isfinite(currentOuter) ||
            !std::isfinite(outerDifference) ||
            std::abs(outerDifference) <=
                100.0 * std::numeric_limits<Real>::epsilon()) {
            return predicted;
        }
        const Real ratio =
            (targetOuterVoltage_V - currentOuter) / outerDifference;
        if (!std::isfinite(ratio) || std::abs(ratio) > 4.0)
            return predicted;
        VectorXd stateIncrement = ratio * (current.x - previous.x);
        Real voltageIncrement =
            ratio * (current.lambda - previous.lambda);
        // Reuse the device's quasi-Fermi trust region for the predictor.  A
        // perfectly finite secant can otherwise extrapolate a low-density node
        // into a regime where both continuity derivatives underflow.  Scale
        // the complete bordered increment together so the branch direction is
        // retained rather than clipping individual state components.
        if (system_.limitUpdate)
            system_.limitUpdate(current.x, stateIncrement, voltageIncrement);
        predicted.x = current.x + stateIncrement;
        if (system_.predictState) {
            try { predicted.x=system_.predictState(previous.x,current.x,ratio); }
            catch(const std::exception&) { return current; }
            if(predicted.x.size()!=current.x.size())return current;
        }
        predicted.lambda = current.lambda + voltageIncrement;
        if (!predicted.x.allFinite() || !std::isfinite(predicted.lambda))
            return current;
        // Only police predictors extrapolated from an already converged
        // device state.  A secant that moves such a state far outside the
        // device residual envelope is not a useful globalization seed; fall
        // back to the last accepted point and let bordered Newton construct a
        // local tangent instead.
        try {
            const Real referenceTolerance =
                config_.inexactDeviceForcingEnabled
                ? config_.inexactDeviceToleranceMax
                : config_.equationTolerance;
            const Real currentResidual = infinityNorm(
                system_.residual(current.x, current.lambda));
            if (currentResidual <= referenceTolerance) {
                const Real predictedResidual = infinityNorm(
                    system_.residual(predicted.x, predicted.lambda));
                const Real allowedResidual = config_.filterEnvelopeFactor *
                    std::max(referenceTolerance, currentResidual);
                if (!std::isfinite(predictedResidual) ||
                    predictedResidual > allowedResidual) {
                    return current;
                }
            }
        } catch (const std::exception&) {
            return current;
        }
        return predicted;
    }

private:
    derivative_recovery::DerivativeObservation protectedBootstrapObservation(
        const ArclengthState& before,const ArclengthState& candidate,
        const VectorXd& f,const VectorXd& fVoltage,Real load,
        const VectorXd& actual,Real actualLoad,Real resistance,
        const std::function<SparseMatrixd(const VectorXd&,Real)>& selectedJacobian,
        bool fullDerivative=false) const
    {
        const auto coordinates=linearizationCoordinates(before);
        const bool relative=(coordinates.array()!=1.).any();
        const auto& columns=fullDerivative?system_.jacobianInColumns:
            (system_.postProtectionDerivativeRecovery?system_.protectedJacobianInColumns:system_.bootstrapJacobianInColumns);
        const auto j=relative?columns(before.x,before.lambda,coordinates.head(before.x.size())):
            selectedJacobian(before.x,before.lambda);
        const auto port=relative?currentLinearization_.linearizeInColumns(before.x,before.lambda,coordinates.head(before.x.size())):
            currentLinearization_.linearize(before.x,before.lambda);
        const VectorXd applied=(candidate.x-before.x).cwiseQuotient(coordinates.head(before.x.size()));
        const Real dv=candidate.lambda-before.lambda;
        VectorXd model;
        Real predictedLoad;
        if(fullDerivative) {
            // Match the existing automatic Full-candidate formula and arithmetic.
            model=f+j*applied+fVoltage*dv;
            predictedLoad=load+config_.voltageCoefficient*dv+
                resistance*(port.stateDerivative.dot(applied)+port.parameterDerivative*dv);
        } else {
            // Preserve assembled coefficients; weak bootstrap rows require stable accumulation.
            using MP=linear_refinement::MP;
            std::vector<MP> sums(f.size());
            for(Eigen::Index i=0;i<f.size();++i)sums[i]=MP(f[i])+MP(fVoltage[i])*MP(dv);
            for(int c=0;c<j.outerSize();++c)for(SparseMatrixd::InnerIterator z(j,c);z;++z)
                sums[z.row()]+=MP(z.value())*MP(applied[z.col()]);
            model.resize(f.size());
            for(Eigen::Index i=0;i<f.size();++i)model[i]=static_cast<Real>(sums[i]);
            const VectorXd circuit=resistance*port.stateDerivative;
            MP modelLoad=MP(load)+MP(config_.voltageCoefficient+resistance*port.parameterDerivative)*MP(dv);
            for(Eigen::Index i=0;i<applied.size();++i)modelLoad+=MP(circuit[i])*MP(applied[i]);
            predictedLoad=static_cast<Real>(modelLoad);
        }
        const auto phi=[&](const VectorXd& r,Real l){return .5*(r.squaredNorm()/(config_.equationTolerance*config_.equationTolerance)+
            std::pow(l/config_.loadLineTolerance_V,2));};
        if(!model.allFinite() || !std::isfinite(predictedLoad))
            throw std::runtime_error("nonfinite protected bootstrap model");
        derivative_recovery::DerivativeObservation o;
        o.valid=actual.allFinite()&&std::isfinite(actualLoad);
        o.before=phi(f,load);o.after=phi(actual,actualLoad);o.modelAfter=phi(model,predictedLoad);
        o.physicalGates=infinityNorm(actual)<=coupledEffectiveEquationTolerance(config_,actualLoad) &&
            std::isfinite(actualLoad)&&std::abs(actualLoad)<=config_.loadLineTolerance_V &&
            (!system_.convergenceSatisfied||system_.convergenceSatisfied(candidate.x,candidate.lambda));
        return o;
    }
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
                                       Real deltaVoltage) const
    {
        const Real magnitude = std::max(
            infinityNorm(deltaState), std::abs(deltaVoltage));
        if (!(magnitude > 0.0))
            return 0.0;
        const Real epsilon = config_.currentDirectionalStep / magnitude;
        const VectorXd plusState = state.x + epsilon * deltaState;
        const VectorXd minusState = state.x - epsilon * deltaState;
        const Real plus = current_(
            plusState, state.lambda + epsilon * deltaVoltage);
        const Real minus = current_(
            minusState, state.lambda - epsilon * deltaVoltage);
        return (plus - minus) / (2.0 * epsilon);
    }

    bool solveSchurUpdate(const ArclengthState& state,
                          const VectorXd& f,
                          const VectorXd& fLambda,
                          Real loadResidual,
                          Real resistance,
                          VectorXd& deltaState,
                          Real& deltaVoltage,
                          std::string& failureReason) const
    {
        VectorXd a(state.x.size());
        VectorXd z(state.x.size());
        const bool pairSolved = system_.solveJacobianPair
            ? system_.solveJacobianPair(
                  state.x, state.lambda, -f, fLambda, a, z)
            : (system_.solveJacobian(state.x, state.lambda, -f, a) &&
               system_.solveJacobian(state.x, state.lambda, fLambda, z));
        if (!pairSolved) {
            failureReason = "device Jacobian solve failed";
            return false;
        }
        const Real currentAlongA = directionalCurrentDerivative(state, a, 0.0);
        const Real currentAlongZ = directionalCurrentDerivative(state, z, 0.0);
        const VectorXd zero = VectorXd::Zero(state.x.size());
        const Real currentAlongVoltage =
            directionalCurrentDerivative(state, zero, 1.0);
        const Real denominator = config_.voltageCoefficient +
            resistance * currentAlongVoltage -
            resistance * currentAlongZ;
        if (!std::isfinite(denominator) ||
            std::abs(denominator) <=
                100.0 * std::numeric_limits<Real>::epsilon()) {
            failureReason = "singular coupled load-line denominator";
            return false;
        }
        deltaVoltage =
            (-loadResidual - resistance * currentAlongA) / denominator;
        deltaState = a - z * deltaVoltage;
        return deltaState.allFinite() && std::isfinite(deltaVoltage);
    }

    VectorXd linearizationCoordinates(const ArclengthState& state) const {
        VectorXd t=VectorXd::Ones(state.x.size()+1);
        if(!system_.columnScales||!system_.jacobianInColumns||
           !system_.bootstrapJacobianInColumns||!currentLinearization_.linearizeInColumns)return t;
        const auto s=system_.columnScales(state);
        if(s.size()!=t.size()||!s.allFinite()||(s.array()<=0.).any())throw std::invalid_argument("invalid population column coordinates");
        // Keep the established ordinary-state arithmetic exactly. Extreme
        // carrier columns alone use relative increments; x remains physical.
        for(Eigen::Index i=0;i<state.x.size();++i)
            if(s[i]<std::sqrt(std::numeric_limits<Real>::min()))t[i]=s[i];
        return t;
    }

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
                                   CoupledLoadLineResult::IterationTrace* report=nullptr) const
    {
        if(report) {
            report->extendedLinearRefinementUsed=false;
            report->extendedLinearRefinementCorrections=0;
            report->linearGateAbsolute=report->linearGateAbsoluteTolerance=
                report->linearGateBackward=report->linearGateBackwardTolerance=
                    std::numeric_limits<Real>::quiet_NaN();
        }
        if (!system_.jacobian || !currentLinearization_.linearize) {
            failureReason = "direct bordered callbacks are unavailable";
            return false;
        }
        const Eigen::Index n = state.x.size();
        const VectorXd coordinates=linearizationCoordinates(state);
        const bool relative=(coordinates.array()!=1.).any();
        const auto& direct=fullDerivative?system_.jacobianInColumns:
            (system_.postProtectionDerivativeRecovery?system_.protectedJacobianInColumns:system_.bootstrapJacobianInColumns);
        const SparseMatrixd deviceJacobian=relative?direct(state.x,state.lambda,coordinates.head(n)):
            selectedJacobian(state.x,state.lambda);
        auto prescribed=system_.prescribedRows?system_.prescribedRows(state.x,state.lambda):diagonalConstraintRows(deviceJacobian);
        const ArclengthScalarLinearization currentLinearization=relative?
            currentLinearization_.linearizeInColumns(state.x,state.lambda,coordinates.head(n)):
            currentLinearization_.linearize(state.x,state.lambda);
        VectorXd physicalColumns=system_.columnScales?system_.columnScales(state):VectorXd::Ones(n+1);
        if(physicalColumns.size()==n+1)physicalColumns.array()/=coordinates.array();
        if(physicalColumns.size()!=n+1 || !physicalColumns.allFinite() || (physicalColumns.array()<=0.).any()) {
            failureReason="invalid physical column scales";return false;
        }
        if (deviceJacobian.rows() != n || deviceJacobian.cols() != n ||
            f.size() != n || fLambda.size() != n ||
            currentLinearization.stateDerivative.size() != n ||
            !currentLinearization.stateDerivative.allFinite() ||
            !std::isfinite(currentLinearization.parameterDerivative)) {
            std::ostringstream detail;
            detail << "direct bordered dimensions or current derivative are invalid: state=" << n
                   << " J=" << deviceJacobian.rows() << "x" << deviceJacobian.cols()
                   << " f=" << f.size() << " F_V=" << fLambda.size()
                   << " I_x=" << currentLinearization.stateDerivative.size()
                   << " I_x_finite=" << currentLinearization.stateDerivative.allFinite()
                   << " I_V_finite=" << std::isfinite(currentLinearization.parameterDerivative);
            failureReason = detail.str();
            return false;
        }

        const VectorXd circuitStateDerivative = config_.decimalResistance
            ? currentLinearization.stateDerivative.unaryExpr([&](Real derivative) {
                return LoadLineResidual::currentDerivative(resistance, derivative, config_.decimalResistance);
            }).eval()
            : (resistance * currentLinearization.stateDerivative).eval();
        const Real circuitVoltageDerivative = LoadLineResidual::voltageDerivative(
            config_.voltageCoefficient, resistance, currentLinearization.parameterDerivative,
            config_.decimalResistance);
        if (!circuitStateDerivative.allFinite() ||
            !std::isfinite(circuitVoltageDerivative)) {
            failureReason = "direct bordered circuit row is non-finite";
            return false;
        }

        const auto system = detail::buildBorderedLoadLineSystem(
            deviceJacobian, f, fLambda, circuitStateDerivative, circuitVoltageDerivative,
            loadResidual, physicalColumns, prescribed, failureReason);
        if (!system) return false;
        const auto& [rawAugmented, rowScaledAugmented, augmented, rawRhs,
                     rhs, rowScale, columnScale] = *system;
        VectorXd scaledUpdate;
        bool updateUsesColumnScaling = true;
        std::vector<std::string> backendDiagnostics;
        const auto recordCandidate = [&](const std::string& backend,
                                         const SparseMatrixd& matrix,
                                         const VectorXd& candidate) {
            const Real residual = candidate.size() == matrix.cols() &&
                    candidate.allFinite()
                ? infinityNorm(matrix * candidate - rhs)
                : std::numeric_limits<Real>::infinity();
            const Real updateNorm = candidate.size() > 0 && candidate.allFinite()
                ? infinityNorm(candidate)
                : std::numeric_limits<Real>::infinity();
            std::ostringstream detail;
            detail << backend << "_residual=" << std::scientific
                   << std::setprecision(9) << residual
                   << "," << backend << "_update_inf=" << updateNorm;
            backendDiagnostics.push_back(detail.str());
            return residual;
        };
        if (config_.linearSolver == "direct_bordered_qr") {
            if (solveSpqrSystem(rowScaledAugmented, rhs, scaledUpdate)) {
                const Real spqrResidual = recordCandidate(
                    "spqr", rowScaledAugmented, scaledUpdate);
                const Real spqrTolerance = 1.0e-8 *
                    std::max(Real{1.0}, infinityNorm(rhs));
                if (!std::isfinite(spqrResidual) ||
                    spqrResidual > spqrTolerance) {
                    scaledUpdate.resize(0);
                } else {
                    updateUsesColumnScaling = false;
                }
            } else {
                backendDiagnostics.emplace_back("spqr_failed");
            }
        }
        // An explicit PARDISO selection must reach the full bordered matrix,
        // including refinement solves, rather than only auxiliary device solves.
        // Keep the historical default and the explicit QR policy unchanged.
        std::unique_ptr<LinearSolver> localPardiso;
        auto& pardiso=retainedPardiso?*retainedPardiso:localPardiso;
        std::unique_ptr<LinearSolver> primaryUmfpack;
        const char* backendOverride = std::getenv("VELA_LINEAR_SOLVER");
        if (config_.linearSolver != "direct_bordered_qr" &&
            LinearSolver::selectedBackend() == "pardiso_mkl") {
            try {
                // A retained solver still compares the exact reduced sparsity.
                // Recompute numeric factors for each distinct Newton update.
                if (pardiso) pardiso->clearNumericCache();
                else pardiso = std::make_unique<LinearSolver>("pardiso_mkl");
                scaledUpdate = pardiso->solve(augmented, rhs, prescribed);
                recordCandidate("pardiso_mkl", augmented, scaledUpdate);
            } catch (const std::exception& error) {
                failureReason = std::string("direct bordered PARDISO failed: ") + error.what();
                return false;
            }
        } else if (config_.linearSolver == "direct_bordered" &&
                   backendOverride && std::string_view(backendOverride) == "umfpack") {
            try {
                primaryUmfpack = std::make_unique<LinearSolver>("umfpack");
                scaledUpdate = primaryUmfpack->solve(augmented, rhs, prescribed);
                recordCandidate("umfpack", augmented, scaledUpdate);
                incrementPerformanceCounter("linear.bordered_umfpack_primary");
            } catch (const std::exception& error) {
                failureReason = std::string("direct bordered UMFPACK failed: ") + error.what();
                return false;
            }
        }
        LinearSolver lu("sparselu");
        if (scaledUpdate.size() != n + 1) {
            try {
                scaledUpdate = lu.solve(augmented,rhs,prescribed);
                recordCandidate("eigen_lu", augmented, scaledUpdate);
            } catch (const std::exception&) {
                scaledUpdate.resize(0);
            }
        }
        if (scaledUpdate.size() != n + 1) {
            if (solveUmfPackSystem(augmented, rhs, scaledUpdate)) {
                const Real umfpackResidual = recordCandidate(
                    "umfpack", augmented, scaledUpdate);
                const Real umfpackTolerance = 1.0e-8 *
                    std::max(Real{1.0}, infinityNorm(rhs));
                if (!std::isfinite(umfpackResidual) ||
                    umfpackResidual > umfpackTolerance) {
                    scaledUpdate.resize(0);
                }
            } else {
                backendDiagnostics.emplace_back("umfpack_failed");
                scaledUpdate.resize(0);
            }
            if (scaledUpdate.size() != n + 1 &&
                solveSpqrSystem(rowScaledAugmented, rhs, scaledUpdate)) {
                const Real spqrResidual = recordCandidate(
                    "spqr", rowScaledAugmented, scaledUpdate);
                const Real spqrTolerance = 1.0e-8 *
                    std::max(Real{1.0}, infinityNorm(rhs));
                if (!std::isfinite(spqrResidual) ||
                    spqrResidual > spqrTolerance) {
                    scaledUpdate.resize(0);
                } else {
                    updateUsesColumnScaling = false;
                }
            } else if (scaledUpdate.size() != n + 1) {
                backendDiagnostics.emplace_back("spqr_failed");
            }
            if (scaledUpdate.size() != n + 1) {
                Eigen::SparseLU<SparseMatrixd> relaxedPivotLu;
                relaxedPivotLu.setPivotThreshold(1.0e-2);
                relaxedPivotLu.compute(augmented);
                if (relaxedPivotLu.info() == Eigen::Success) {
                    scaledUpdate = relaxedPivotLu.solve(rhs);
                    recordCandidate("relaxed_eigen_lu", augmented, scaledUpdate);
                    if (relaxedPivotLu.info() != Eigen::Success)
                        scaledUpdate.resize(0);
                } else {
                    backendDiagnostics.emplace_back("relaxed_eigen_lu_failed");
                }
            }
            if (scaledUpdate.size() != n + 1) {
                // Static-pivot regularization is applied only to obtain a
                // factorization.  The update is subsequently audited against
                // the original, unregularized bordered matrix.
                for (const Real shift : {1.0e-14, 1.0e-12, 1.0e-10}) {
                    SparseMatrixd regularized = augmented;
                    for (Eigen::Index diagonal = 0; diagonal <= n; ++diagonal)
                        regularized.coeffRef(diagonal, diagonal) += shift;
                    regularized.makeCompressed();
                    Eigen::SparseLU<SparseMatrixd> regularizedLu;
                    regularizedLu.compute(regularized);
                    if (regularizedLu.info() != Eigen::Success)
                        continue;
                    VectorXd candidate = regularizedLu.solve(rhs);
                    if (regularizedLu.info() != Eigen::Success ||
                        !candidate.allFinite()) {
                        continue;
                    }
                    std::ostringstream shiftName;
                    shiftName << "shift_" << std::scientific
                              << std::setprecision(1) << shift;
                    const Real candidateResidual = recordCandidate(
                        shiftName.str(), augmented, candidate);
                    const Real candidateTolerance = 1.0e-8 *
                        std::max(Real{1.0}, infinityNorm(rhs));
                    if (std::isfinite(candidateResidual) &&
                        candidateResidual <= candidateTolerance) {
                        scaledUpdate = std::move(candidate);
                        break;
                    }
                }
            }
            if (scaledUpdate.size() != n + 1) {
                Eigen::Index currentDerivativeNonzeros = 0;
                for (Eigen::Index i = 0; i < n; ++i) {
                    if (currentLinearization.stateDerivative(i) != 0.0)
                        ++currentDerivativeNonzeros;
                }
                std::ostringstream detail;
                detail << "direct bordered factorization failed; n=" << n + 1
                       << "; nnz=" << augmented.nonZeros()
                       << "; rhs_inf=" << std::scientific
                       << std::setprecision(9) << infinityNorm(rhs)
                       << "; current_derivative_nnz="
                       << currentDerivativeNonzeros
                       << "; current_derivative_inf="
                       << infinityNorm(currentLinearization.stateDerivative);
                for (const std::string& backend : backendDiagnostics)
                    detail << "; " << backend;
                failureReason = detail.str();
                return false;
            }
        }
        if (scaledUpdate.size() != n + 1 || !scaledUpdate.allFinite()) {
            failureReason =
                "direct bordered linear solve returned a non-finite update";
            return false;
        }
        const Real linearResidual =
            updateUsesColumnScaling
            ? infinityNorm(augmented * scaledUpdate - rhs)
            : infinityNorm(rowScaledAugmented * scaledUpdate - rhs);
        const Real linearTolerance = 1.0e-8 *
            std::max(Real{1.0}, infinityNorm(rhs));
        if(report) {
            report->linearGateAbsolute=linearResidual;
            report->linearGateAbsoluteTolerance=linearTolerance;
            report->linearGateBackward=report->linearGateBackwardTolerance=std::numeric_limits<Real>::quiet_NaN();
        }
        if (!std::isfinite(linearResidual) ||
            (linearResidual > linearTolerance && config_.directRefinementSteps==0 && !system_.makeTrial && !config_.extendedPrecisionFallback)) {
            failureReason = "direct bordered linear solve residual too large: " + diagnosticReal(linearResidual);
            return false;
        }
        VectorXd update = updateUsesColumnScaling
            ? VectorXd(columnScale.array() * scaledUpdate.array())
            : scaledUpdate;
        if (config_.directRefinementSteps > 0 || config_.minimumOriginalCorrections>0 || system_.makeTrial || config_.extendedPrecisionFallback) {
            // Always measure the original system, including a candidate obtained
            // from a regularized factorization or the row-scaled QR path.
            const auto evaluateDefect = config_.linearDefectEvaluator(bool(pardiso));
            const int minimumCorrections = config_.minimumOriginalCorrections;
            const VectorXd originalResidual = -rawRhs;
            std::optional<linear_refinement::PreparedMpDefect<Real>> prepared;
            // A mandatory correction will check another direction against this same matrix.
            if (evaluateDefect == linear_refinement::highPrecisionDefect && minimumCorrections > 0)
                prepared.emplace(rawAugmented);
            const auto calculateDefect = [&](const VectorXd& direction) {
                if (prepared)
                    return prepared->evaluate(originalResidual, direction);
                return evaluateDefect(rawAugmented, originalResidual, direction);
            };
            auto defect = calculateDefect(update);
            constexpr Real backwardTolerance = 1.0e-10;
            const auto reportDefect=[&]() {
                if(report) {
                    report->linearGateAbsolute=infinityNorm(defect.values.cwiseProduct(rowScale));
                    report->linearGateBackward=defect.backwardMax;
                    report->linearGateBackwardTolerance=backwardTolerance;
                }
            };
            reportDefect();
            const auto defectScore=[&](const auto& d){return std::max(d.backwardMax/backwardTolerance,
                infinityNorm(d.values.cwiseProduct(rowScale))/linearTolerance);};
            if (minimumCorrections>0 || defectScore(defect)>1.) {
                LinearSolver correctionLu("sparselu");
                // Population columns span many decades. Its mandatory
                // original-system accuracy audit also requires an automatic
                // correction budget; keep legacy QF defaults unchanged.
                const int corrections=system_.makeTrial
                    ? std::max({3,config_.directRefinementSteps,minimumCorrections}):
                      std::max(config_.directRefinementSteps,minimumCorrections);
                for (int k = 0; k < corrections &&
                     (k<minimumCorrections || defectScore(defect)>1.); ++k) {
                    const VectorXd correctionRhs = -defect.values.cwiseProduct(rowScale);
                    VectorXd correction;
                    try {
                        LinearSolver& refinementSolver = pardiso ? *pardiso
                            : (primaryUmfpack ? *primaryUmfpack : correctionLu);
                        correction = refinementSolver.solve(augmented, correctionRhs, prescribed);
                    } catch (const std::exception& error) {
                        failureReason = std::string("direct bordered refinement failed: ") + error.what();
                        return false;
                    }
                    if (!correction.allFinite()) {
                        failureReason = "direct bordered refinement correction failed";
                        return false;
                    }
                    VectorXd candidate = update + correction.cwiseProduct(columnScale);
                    if (!candidate.allFinite()) {
                        failureReason = "direct bordered refinement update is non-finite";
                        return false;
                    }
                    auto next = calculateDefect(candidate);
                    if (k>=minimumCorrections && defectScore(next) >= defectScore(defect))
                        break;
                    update = std::move(candidate);
                    defect = std::move(next);
                    reportDefect();
                }
            }
#if defined(VELA_HAS_UMFPACK) && !defined(VELA_ARITHMETIC_EXTENDED80)
            if (pardiso && minimumCorrections > 0 &&
                !config_.extendedPrecisionFallback && defectScore(defect) > 1.0) {
                // A fresh binary64 factorization can recover weak rows after
                // PARDISO refinement stalls. Audit the same bordered equations.
                incrementPerformanceCounter("linear.bordered_umfpack_recovery_attempts");
                try {
                    LinearSolver independent("umfpack");
                    VectorXd candidate = columnScale.cwiseProduct(
                        independent.solve(augmented, rhs, prescribed));
                    auto next = calculateDefect(candidate);
                    if (defectScore(next) <= 1.0) {
                        runtimeLogInfo("direct bordered UMFPACK accuracy recovery: PARDISO backward error=" +
                            diagnosticReal(defect.backwardMax) +
                            " UMFPACK backward error=" + diagnosticReal(next.backwardMax));
                        update = std::move(candidate);
                        defect = std::move(next);
                        reportDefect();
                        incrementPerformanceCounter("linear.bordered_umfpack_recovery_accepted");
                    }
                } catch (const std::exception&) {
                    // Keep the audited PARDISO direction and its failure diagnostics.
                }
            }
#endif
            if (config_.extendedPrecisionFallback && defectScore(defect)>1.) {
                // Re-factor the same equilibrated matrix in a wider type. Keep
                // affine substitution and public directions binary64, and audit
                // every candidate against the original unscaled matrix.
                // Intermediate candidates may be worse; only the best audited
                // direction is published, after a bounded correction chain.
                try {
                    LinearSolver extended("sparselu_long_double");
                    VectorXd candidate=columnScale.cwiseProduct(extended.solve(augmented,rhs,prescribed));
                    for(int k=0;k<=8;++k) {
                        if(!candidate.allFinite()) break;
                        auto next=linear_refinement::highPrecisionDefect(rawAugmented,-rawRhs,candidate);
                        if(defectScore(next)<defectScore(defect)) {
                            update=candidate;defect=next;reportDefect();
                            if(report) {report->extendedLinearRefinementUsed=true;report->extendedLinearRefinementCorrections=k;}
                        }
                        if(defectScore(defect)<=1. || k==8) break;
                        const VectorXd correctionRhs=-next.values.cwiseProduct(rowScale);
                        candidate+=columnScale.cwiseProduct(extended.solve(augmented,correctionRhs,prescribed));
                    }
                } catch(const std::exception& error) {
                    // A failed recovery cannot certify a direction; retain the
                    // original defect and let the unchanged gates reject it.
                    backendDiagnostics.push_back(std::string("extended_refinement_failed=")+error.what());
                }
            }
            if (config_.extendedPrecisionFallback && system_.makeTrial && pardiso &&
                defectScore(defect) > 1.) {
                // A correction rounded back to the public coordinates can
                // temporarily worsen the largest weak-row defect. Try an
                // independent factorization and audit each candidate against
                // the original matrix before publishing it.
                try {
                    LinearSolver independent("sparselu");
                    VectorXd candidate = update;
                    auto candidateDefect = defect;
                    for (int k = 1; k <= 12 && defectScore(defect) > 1.; ++k) {
                        const VectorXd correctionRhs =
                            -candidateDefect.values.cwiseProduct(rowScale);
                        candidate += columnScale.cwiseProduct(
                            independent.solve(augmented, correctionRhs, prescribed));
                        if (!candidate.allFinite()) break;
                        candidateDefect = calculateDefect(candidate);
                        if (defectScore(candidateDefect) < defectScore(defect)) {
                            update = candidate;
                            defect = candidateDefect;
                            reportDefect();
                            backendDiagnostics.push_back("independent_refinement_corrections=" +
                                std::to_string(k));
                        }
                    }
                } catch (const std::exception& error) {
                    backendDiagnostics.push_back(std::string("independent_refinement_failed=") +
                        error.what());
                }
            }
            if (defect.backwardMax > backwardTolerance) {
                std::ostringstream detail;
                detail << "direct bordered refinement did not meet componentwise accuracy: "
                       << std::scientific << defect.backwardMax;
                Eigen::Index worstRow=0;
                defect.componentwiseBackwardErrors.maxCoeff(&worstRow);
                detail << "; worst_row=" << worstRow
                       << "; absolute_defect=" << defect.values[worstRow];
                try {
                    linear_refinement::exportFailedSystem(rawAugmented, rawRhs,
                        update, rowScale, columnScale, defect);
                } catch (const std::exception& error) {
                    detail << "; forensic_export_failed=" << error.what();
                }
                failureReason = detail.str();
                return false;
            }
            const Real refinedScaledResidual =
                infinityNorm(defect.values.cwiseProduct(rowScale));
            if (!std::isfinite(refinedScaledResidual) ||
                refinedScaledResidual > linearTolerance) {
                failureReason = "direct bordered refined residual exceeds the scaled tolerance";
                return false;
            }
        }
        // Backward error above is in the directly assembled column basis.
        // Publish physical population increments to update protection and RMS.
        update.array()*=coordinates.array();
        if(!update.allFinite()){failureReason="relative population direction cannot be represented in physical coordinates";return false;}
        deltaState = update.head(n);
        deltaVoltage = update(n);
        return true;
    }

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
