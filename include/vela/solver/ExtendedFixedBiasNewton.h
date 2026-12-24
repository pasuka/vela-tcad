#pragma once

#include "vela/equation/ExtendedPopulationDevice.h"
#include "vela/solver/DensityUpdateConvergence.h"
#include "vela/solver/PopulationState.h"
#include "vela/simulation/ExtendedBorderedLoadLine.h"
#include <functional>
#include <optional>
#include <string>

namespace vela {

struct ExtendedFixedBiasUpdateReferences {
    int digits = 5;
    long double potential_V = 0.025852L;
    long double electron_cm3 = 1e10L;
    long double hole_cm3 = 1e10L;
};

struct ExtendedRhsGrowthControl {
    long double factor;
    bool enforce;
};

struct ExtendedRhsGrowthReport {
    long double initialNorm;
    long double peakNorm;
    std::optional<int> firstExceededUpdate;
};

struct ExtendedFixedBiasUpdateObservation {
    int update;
    bool usedRecoveryJacobian;
    std::size_t protectedElectrons, protectedHoles;
    long double alpha, updateError, scaledResidualBefore, scaledResidualAfter;
    const ExtendedVector& residual;
    long double current_A_per_um, loadResidual_V;
};

struct ExtendedFixedBiasNewtonConfig {
    int maxUpdates;
    int maxBacktracks;
    int refinementCorrections;
    long double damping;
    long double maxLinearBackwardError;
    long double maxScaledLinearDefect;
    ExtendedFixedBiasUpdateReferences updateError;
    PopulationUpdateConfig protection;
    bool lineSearch;
    std::optional<BasicPopulationTrialLimits<long double>> exactProtection;
    std::optional<ExtendedRhsGrowthControl> rhsGrowth = std::nullopt;
    bool refineToLinearGoal = false;
    ExtendedLinearDefectMethod linearDefectMethod = ExtendedLinearDefectMethod::mp100;
    // Optional fixed-bias linearization for the iteration immediately after
    // an accepted local_nonpositive rewrite. The original residual is retained.
    std::function<ExtendedSparseMatrix(const ExtendedPopulationState&)> afterLocalProtectionJacobian = {};
    std::function<void(const ExtendedPopulationState&, const ExtendedFixedBiasUpdateObservation&)> observeAcceptedUpdate = {};
    /// Additional physical acceptance on the same assembled trial frame.
    std::function<bool(const ExtendedPopulationDeviceSystem&)> physicalAcceptance = {};
    /// Reconstruct analytically eliminated populations in a fixed-Fermi equilibrium trial.
    std::function<void(ExtendedPopulationState&)> projectEquilibriumPopulations = {};
    /// Certify an exact-equilibrium seed against the ordinary assembled equations.
    /// When set, the same row-scaled residual limit also applies after an update.
    std::optional<long double> scaledResidualTolerance = std::nullopt;
    ExtendedBorderedFactorCache* linearFactorCache = nullptr;
    /// Cap only the line-search weight of depleted carrier rows using the
    /// physical update references. The original residual still certifies a step.
    bool lineSearchUsesDensityReferences = false;
};

struct ExtendedFixedBiasNewtonResult {
    ExtendedPopulationState state;
    BasicDensityUpdateError<long double> updateError;
    int updates = 0;
    Eigen::Index factoredDimension = 0;
    long double scaledResidual = 0;
    long double linearBackwardError = 0;
    Eigen::Index worstLinearBackwardRow = -1;
    long double scaledLinearDefect = 0;
    long double acceptedAlpha = 0;
    bool certifiedSeed = false;
    bool converged = false;
    std::string failure;
    std::optional<ExtendedRhsGrowthReport> rhsGrowth;
    long double rawScaledLinearDefect = 0;
    // Present only for the converged frame, never for a discarded trial.
    ExtendedContactCurrents contactCurrents;
};

using ExtendedFixedBiasAssembly =
    std::function<ExtendedPopulationDeviceSystem(const ExtendedPopulationState&)>;

/// Solve the population equations at the seed's fixed contact voltage.
/// Stop on the physical native-style update metric after an admissible trial.
/// The returned state is never narrowed and is distinct from publication of
/// an accepted sweep point by the calling stage.
ExtendedFixedBiasNewtonResult solveExtendedFixedBiasNewton(
    const ExtendedPopulationState& seed, const ExtendedFixedBiasNewtonConfig& config,
    const ExtendedFixedBiasAssembly& assemble);

struct ExtendedSeriesResistorNewtonConfig {
    long double resistance_ohm_um;
    long double tolerance_V;
    long double contactReference_V;
    std::size_t contactAliases;
    int direction;
    bool enforceLoadLine;
    // Eliminate fixed contact potentials and fold driven contact potentials into the circuit voltage.
    bool eliminateContactPotentials = false;
};

struct ExtendedConservativePort {
    ExtendedVector derivative;
    long double current_A_per_um;
};

struct ExtendedSeriesResistorFrame {
    ExtendedPopulationDeviceSystem device;
    ExtendedVector portDerivative;
    long double current_A_per_um;
    // A row-equivalent form of the pad current after adding conductor KCL.
    // Acceptance and reporting still use the actual pad reaction.
    std::optional<ExtendedConservativePort> conservativePort;
    // Optional split terminal currents evaluated together with the residual.
    ExtendedContactCurrents contactCurrents;
};

using ExtendedSeriesResistorAssembly =
    std::function<ExtendedSeriesResistorFrame(const ExtendedPopulationState&)>;

// The optional recovery assembly must retain the same residual and current
// while supplying consistent device and circuit derivatives.
ExtendedFixedBiasNewtonResult solveExtendedSeriesResistorNewton(
    const ExtendedPopulationState& seed, const ExtendedFixedBiasNewtonConfig& config,
    const ExtendedSeriesResistorNewtonConfig& circuit,
    const ExtendedSeriesResistorAssembly& assemble,
    const ExtendedSeriesResistorAssembly& assembleAfterLocalProtection = {});

} // namespace vela
