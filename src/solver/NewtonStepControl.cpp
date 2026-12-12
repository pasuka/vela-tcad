#include "NewtonInternal.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vela {

namespace newton_detail {

static bool clampQuasiFermiStep(VectorXd& step,
                         const DopingModel& doping,
                         Real globalLimit,
                         Real minorityLimit,
                         int nodeCount)
{
    if (globalLimit <= 0.0 && minorityLimit <= 0.0)
        return false;

    const auto resolveLimit = [&](bool isMinority) -> Real {
        if (isMinority && minorityLimit > 0.0)
            return globalLimit > 0.0 ? std::min(globalLimit, minorityLimit)
                                     : minorityLimit;
        return globalLimit;
    };
    const auto clampEntry = [&](int index, Real limit) -> bool {
        if (limit <= 0.0)
            return false;
        if (step(index) > limit) {
            step(index) = limit;
            return true;
        }
        if (step(index) < -limit) {
            step(index) = -limit;
            return true;
        }
        return false;
    };

    bool clippedQuasiFermi = false;
    for (int i = 0; i < nodeCount; ++i) {
        const Real net = doping.netDoping(i);
        const bool electronMinority = net < 0.0; // p-type node
        const bool holeMinority = net > 0.0;     // n-type node
        clippedQuasiFermi |= clampEntry(nodeCount + i, resolveLimit(electronMinority));
        clippedQuasiFermi |= clampEntry(2 * nodeCount + i, resolveLimit(holeMinority));
    }
    return clippedQuasiFermi;
}

bool applyConfiguredQuasiFermiStepCaps(VectorXd& step,
                                       const NewtonConfig& cfg,
                                       int nodeCount,
                                       Real potentialScale,
                                       const DopingModel& doping)
{
    const Real globalLimit = cfg.quasiFermiUpdateLimit_V > 0.0
        ? cfg.quasiFermiUpdateLimit_V / potentialScale
        : 0.0;
    const Real minorityLimit = cfg.quasiFermiUpdateLimitMinority_V > 0.0
        ? cfg.quasiFermiUpdateLimitMinority_V / potentialScale
        : 0.0;
    return clampQuasiFermiStep(step, doping, globalLimit, minorityLimit, nodeCount);
}

Real configuredQuasiFermiUniformStepScale(const VectorXd& step,
                                          const NewtonConfig& cfg,
                                          int nodeCount,
                                          Real potentialScale,
                                          const DopingModel& doping)
{
    VectorXd componentLimited = step;
    if (!applyConfiguredQuasiFermiStepCaps(
            componentLimited, cfg, nodeCount, potentialScale, doping)) {
        return 1.0;
    }

    Real scale = 1.0;
    for (int i = nodeCount; i < 3 * nodeCount; ++i) {
        const Real magnitude = std::abs(step(i));
        if (magnitude > 0.0) {
            scale = std::min(scale, std::abs(componentLimited(i)) / magnitude);
        }
    }
    return scale;
}

bool applyConfiguredStepCaps(VectorXd& step,
                             const NewtonConfig& cfg,
                             int nodeCount,
                             Real potentialScale,
                             const DopingModel& doping)
{
    if (cfg.maxUpdate > 0.0) {
        const Real maxAbsStep = step.cwiseAbs().maxCoeff();
        if (maxAbsStep > cfg.maxUpdate)
            step *= cfg.maxUpdate / maxAbsStep;
    }

    if (cfg.quasiFermiUpdateLimitMode == "uniform_trust_region") {
        const Real scale = configuredQuasiFermiUniformStepScale(
            step, cfg, nodeCount, potentialScale, doping);
        if (scale < 1.0)
            step *= scale;
        // The complete Newton vector was scaled by one scalar, so it remains
        // a descent direction for the linearized residual.  No Poisson
        // sub-block recorrection is needed (and doing one would destroy that
        // direction-preserving property).
        return false;
    }

    return applyConfiguredQuasiFermiStepCaps(
        step, cfg, nodeCount, potentialScale, doping);
}

static void recorrectPoissonStepForClippedQuasiFermi(VectorXd& step,
                                              const SparseMatrixd& J,
                                              const VectorXd& residual,
                                              int nodeCount)
{
    if (nodeCount <= 0)
        return;

    const SparseMatrixd poissonBlock = sparseBlock(J, 0, 0, nodeCount, nodeCount);
    const SparseMatrixd poissonCarrierCoupling = sparseBlock(
        J, 0, nodeCount, nodeCount, 2 * nodeCount);
    const VectorXd qfStep = step.segment(nodeCount, 2 * nodeCount);
    const VectorXd rhs = -residual.segment(0, nodeCount) - poissonCarrierCoupling * qfStep;
    LinearSolver linearSolver;
    step.segment(0, nodeCount) = linearSolver.solve(poissonBlock, rhs);
}

void applyConfiguredStepCapsAndPoissonRecorrection(VectorXd& step,
                                                   const SparseMatrixd& J,
                                                   const VectorXd& residual,
                                                   const NewtonConfig& cfg,
                                                   int nodeCount,
                                                   Real potentialScale,
                                                   const DopingModel& doping)
{
    const bool clippedQuasiFermi = applyConfiguredStepCaps(
        step, cfg, nodeCount, potentialScale, doping);
    if (clippedQuasiFermi) {
        recorrectPoissonStepForClippedQuasiFermi(step, J, residual, nodeCount);
        // Poisson recorrection replaces the psi block after max_update was
        // applied above and can therefore reintroduce an arbitrarily large
        // full-vector update.  Reapply the public whole-step contract to the
        // recorrected direction; uniform rescaling preserves its block
        // balance and keeps globalization effective.
        if (cfg.maxUpdate > 0.0) {
            const Real maxAbsStep = step.cwiseAbs().maxCoeff();
            if (maxAbsStep > cfg.maxUpdate)
                step *= cfg.maxUpdate / maxAbsStep;
        }
    }
}

} // namespace newton_detail

} // namespace vela
