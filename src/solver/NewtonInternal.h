#pragma once

// Private contracts used by the solver, continuation and diagnostic probes.
// Keep the public NewtonSolver API independent of these implementation types.
#include "vela/solver/NewtonSolver.h"
#include "vela/numerics/ResidualNorm.h"
#include "vela/solver/LinearSolver.h"
#include <cmath>
#include <stdexcept>
#include <utility>

namespace vela::newton_detail {

enum class CorrectionPolicy {
    RowScaled,        // Production refinement preserves the original row-weighted equations.
    Reequilibrated    // The step probe reapplies the initial solve's equilibration.
};

struct TwoSidedL2EquilibratedSystem {
    SparseMatrixd matrix;
    VectorXd rhs;
    VectorXd rowScale;
    VectorXd columnScale;
};

VectorXd packReferencedSolution(
    CoupledDDAssembler& assembler,
    const DDSolution& state,
    const CoupledDDBoundaryConditions& bcs,
    bool checkConsistency = false);

void restoreElectronQuantumPotential(
    CoupledDDAssembler& assembler,
    const DDSolution& state);

ResidualBlockWeights residualWeightsFromConfig(const NewtonConfig& cfg);

ResidualBlockNormValue residualScalesFromConfig(
    const NewtonConfig& cfg,
    const ResidualBlockNormValue& initialBlocks);

NewtonBlockResidualInfo blockResidualInfo(const VectorXd& residual, Index nodeCount);

// A chord is speculative. Only publish the new diagnostics on acceptance,
// so the caller can rebuild the tangent at the last accepted state.
template<class Evaluate, class Merit>
bool acceptPopulationTrial(bool chord, Real& currentMerit, CoupledDDPhysicalDiagnostics& current,
                           Evaluate evaluate, Merit merit)
{
    CoupledDDPhysicalDiagnostics candidate;
    try {
        candidate = evaluate();
    } catch (const std::domain_error&) {
        if (chord)
            return false;
        throw;
    }
    const Real next = merit(candidate);
    if (!std::isfinite(next) || next >= currentMerit ||
        (chord && next > 1. && next > .8 * currentMerit))
        return false;
    current = std::move(candidate);
    currentMerit = next;
    return true;
}

// Dirichlet rows are excluded from the local balance, but their original
// transport flux is needed for the global continuity check. BV contacts can
// prescribe a different set of nodes for each carrier.
inline NewtonStateConvergenceEvaluation populationConvergence(
    const CoupledDDPhysicalDiagnostics& physical, Index nodes,
    const std::vector<Index>& electronContacts, const std::vector<Index>& holeContacts,
    const NewtonConfig& config)
{
    return {blockResidualInfo(physical.residual, nodes),
            evaluateCarrierRowConvergence(physical.constrainedTerms, config.carrierRowConvergence),
            evaluateGlobalContinuityClosure(physical.unconstrainedTerms, electronContacts,
                                            holeContacts, config.globalContinuityClosure)};
}

CoupledDDBoundaryConditions naturalCarrierBoundaries(const CoupledDDBoundaryConditions& bcs);

std::array<int, 2> selectGlobalContinuityReplacementRows(
    const SparseMatrixd&,
    int nodeCount,
    const std::vector<bool>& electronContact,
    const std::vector<bool>& holeContact);

bool applyConfiguredQuasiFermiStepCaps(VectorXd& step,
                                       const NewtonConfig& cfg,
                                       int nodeCount,
                                       Real potentialScale,
                                       const DopingModel& doping);

Real configuredQuasiFermiUniformStepScale(const VectorXd& step,
                                          const NewtonConfig& cfg,
                                          int nodeCount,
                                          Real potentialScale,
                                          const DopingModel& doping);

bool applyConfiguredStepCaps(VectorXd& step,
                             const NewtonConfig& cfg,
                             int nodeCount,
                             Real potentialScale,
                             const DopingModel& doping);

void applyConfiguredStepCapsAndPoissonRecorrection(VectorXd& step,
                                                   const SparseMatrixd& J,
                                                   const VectorXd& residual,
                                                   const NewtonConfig& cfg,
                                                   int nodeCount,
                                                   Real potentialScale,
                                                   const DopingModel& doping);

SparseMatrixd sparseBlock(const SparseMatrixd& matrix,
                          int rowStart,
                          int colStart,
                          int rows,
                          int cols);

Real addCarrierRowRegularization(SparseMatrixd& matrix,
                                 int nodeCount,
                                 Real regularizationScale,
                                 const CoupledDDBoundaryConditions& bcs);

VectorXd continuityRowWeights(
    const CoupledDDAssembler& assembler,
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs,
    const NewtonContinuityRowScalingConfig& cfg,
    const std::vector<CoupledDDCarrierTermDiagnostic>* cachedTerms = nullptr);

SparseMatrixd leftScaleRows(const SparseMatrixd& matrix, const VectorXd& weights);

VectorXd sparseRowL2Norms(const SparseMatrixd& matrix);

VectorXd sparseColumnL2Norms(const SparseMatrixd& matrix);

Real positiveNormSpread(const VectorXd& norms);

TwoSidedL2EquilibratedSystem twoSidedL2Equilibrate(
    const SparseMatrixd& matrix,
    const VectorXd& rhs);

VectorXd solveNewtonLinearSystem(const SparseMatrixd& J, const VectorXd& residual,
                                const VectorXd& rowWeights, const NewtonConfig& cfg,
                                LinearSolver& solver);

VectorXd refineNewtonStep(const SparseMatrixd& J, const VectorXd& residual,
                          const VectorXd& rowWeights, const NewtonConfig& cfg,
                          LinearSolver& solver, VectorXd step, CorrectionPolicy policy);

} // namespace vela::newton_detail
