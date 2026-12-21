#pragma once

#include "DCSweepConfigParsing.h"
#include "vela/material/MaterialDatabase.h"
#include "vela/post/ContactCurrent.h"

namespace vela::sweep_detail {

ContactCurrentEdgeOverrides buildContactCurrentQfFloorOverrides(
    const DeviceMesh& mesh,
    const DDSolution& initial,
    const std::vector<std::string>& contacts);

struct SolvePointAttempt {
    std::optional<std::array<Real, 3>> wellCurrents;
    std::optional<Real> fixedCurrentVoltage;
    int fixedCurrentDeviceSolves = 0;
    int fixedCurrentNewtonIterations = 0;
    std::uint64_t attemptId = 0;
    bool ok = false;
    DDSolution solution;
    DDSolution bestNewtonSolution;
    bool hasBestNewtonSolution = false;
    int bestNewtonIteration = 0;
    Real bestNewtonResidualNorm = std::numeric_limits<Real>::infinity();
    Real bestNewtonContactMajorityQfDrop =
        std::numeric_limits<Real>::infinity();
    std::string failureReason;
    std::string validationDiagnostics;
    std::string solverMethod;
    int gummelIterations = 0;
    int newtonIterations = 0;
    std::string handoffStage;
    std::string newtonConvergenceReason;
    NewtonBlockResidualInfo finalBlockResiduals;
    int carrierRowViolations = 0;
    Real carrierRowMaxRatio = 0.0;
    NewtonGlobalContinuityClosureEvaluation globalContinuityClosure;
    bool carrierRowRecoveryAttempted = false;
    int carrierRowRecoveryElectronRows = 0;
    int carrierRowRecoveryHoleRows = 0;
    int carrierRowRecoveryDensityPasses = 0;
    int carrierRowRecoveryCycles = 0;
    Real carrierRowRecoveryMaxDensityRelativeChange = 0.0;
    Real carrierRowRecoveryMaxPsiDelta_V = 0.0;
    Real carrierRowRecoveryMaxDensityRatio = 0.0;
    NewtonFailureDiagnostics newtonFailureDiagnostics;
    std::vector<NewtonIterationInfo> newtonHistory;
    std::vector<NewtonIterationInfo> newtonTrace;
    Real initialResidualNorm = 0.0;
    Real finalResidualNorm = 0.0;
    std::string initialStateHash;
    DDSolution initialSolution;
    bool hasInitialSolution = false;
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
    ContactCurrentEdgeOverrides contactCurrentOverrides;
    QfBoundsEvaluation qfBoundsEvaluation;
    bool qfBoundsRecovered = false;
    bool nonlinearTraceWritten = false;
};

// References are bound for one sweep. The Poisson seed is consumed only
// once, while a rejected trial never replaces the accepted device state.
struct SweepPointSolver {
    const DeviceMesh& mesh;
    const MaterialDatabase& matdb;
    const DopingModel& doping;
    const DCSweepConfig& sweep;
    const std::unordered_map<std::string, Real>& baseBiases;
    const ContactSpecsMap& contactSpecs;
    const std::vector<RegionFixedChargeSpec>& fixedChargeSpecs;
    const std::vector<InterfaceSheetChargeSpec>& sheetChargeSpecs;
    const NewtonConfig& newton;
    const GummelConfig& gummel;
    const HybridHandoffConfig& hybrid;
    SolverMethod solverMethod;
    const DDSolutionValidationOptions& validationOptions;
    const std::vector<std::string>& contactCurrentQfFloorContacts;
    const ContactCurrent& contactCurrent;
    std::uint64_t nextNonlinearAttemptId = 1;
    std::optional<NewtonResult> singlePointPoisson;

    std::unordered_map<std::string, Real> transportContactBiases(
        const std::unordered_map<std::string, Real>& allBiases) const;
    std::unordered_map<std::string, Real> biasesAt(
        Real voltage, std::optional<Real> fixedCurrentVoltage = std::nullopt) const;
    SolvePointAttempt resumeAccepted(const DDSolution& state);
    SolvePointAttempt solvePoint(Real voltage, const DDSolution* initial,
                                 bool allowContactCurrentQfFloorCapture, bool stabilizePredictor = false);

private:
    SolvePointAttempt solveDevicePoint(Real voltage, const DDSolution* initial,
                                       bool allowContactCurrentQfFloorCapture,
                                       std::optional<Real> fixedCurrentVoltage, bool stabilizePredictor = false,
                                       bool resume = false);
};

} // namespace vela::sweep_detail
