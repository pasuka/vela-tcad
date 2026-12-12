#pragma once

// Private contracts used by the solver, continuation and diagnostic probes.
// Keep the public NewtonSolver API independent of these implementation types.
#include "vela/solver/NewtonSolver.h"
#include "vela/numerics/ResidualNorm.h"
#include "vela/solver/LinearSolver.h"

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
