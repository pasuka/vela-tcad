#include "NewtonInternal.h"
#include "vela/solver/LinearRefinement.h"
#include "vela/core/PerformanceProfiler.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace vela {

namespace newton_detail {

SparseMatrixd sparseBlock(const SparseMatrixd& matrix,
                          int rowStart,
                          int colStart,
                          int rows,
                          int cols)
{
    SparseMatrixd block = matrix.block(rowStart, colStart, rows, cols);
    block.makeCompressed();
    return block;
}

Real addCarrierRowRegularization(SparseMatrixd& matrix,
                                 int nodeCount,
                                 Real regularizationScale,
                                 const CoupledDDBoundaryConditions& bcs)
{
    if (regularizationScale <= 0.0)
        return 0.0;

    std::vector<Real> rowAbsSums(static_cast<std::size_t>(2 * nodeCount), 0.0);
    for (int col = 0; col < 3 * nodeCount; ++col) {
        for (SparseMatrixd::InnerIterator it(matrix, col); it; ++it) {
            const int row = static_cast<int>(it.row());
            if (row >= nodeCount && row < 3 * nodeCount) {
                rowAbsSums[static_cast<std::size_t>(row - nodeCount)] +=
                    std::abs(it.value());
            }
        }
    }

    Real diagonalNormSq = 0.0;
    for (int localRow = 0; localRow < 2 * nodeCount; ++localRow) {
        // Boundary identity equations must stay exact. Stabilize only the
        // physical free-carrier rows, including when exact updates are used.
        if ((localRow < nodeCount && bcs.phin.contains(localRow)) ||
            (localRow >= nodeCount && bcs.phip.contains(localRow - nodeCount)))
            continue;
        const int row = nodeCount + localRow;
        const Real diagonal = matrix.coeff(row, row);
        const Real sign = diagonal < 0.0 ? -1.0 : 1.0;
        const Real addition =
            sign * regularizationScale * rowAbsSums[static_cast<std::size_t>(localRow)];
        matrix.coeffRef(row, row) += addition;
        diagonalNormSq += addition * addition;
    }
    matrix.makeCompressed();
    return std::sqrt(diagonalNormSq);
}

VectorXd continuityRowWeights(
    const CoupledDDAssembler& assembler,
    const VectorXd& state,
    const CoupledDDBoundaryConditions& bcs,
    const NewtonContinuityRowScalingConfig& cfg,
    const std::vector<CoupledDDCarrierTermDiagnostic>* cachedTerms)
{
    const int N = static_cast<int>(assembler.numNodes());
    VectorXd weights = VectorXd::Ones(3 * N);
    if (!cfg.enabled)
        return weights;

    const auto computedTerms = cachedTerms == nullptr
        ? assembler.carrierContinuityEquationTermDiagnostics(state, bcs)
        : std::vector<CoupledDDCarrierTermDiagnostic>{};
    const auto& terms = cachedTerms == nullptr ? computedTerms : *cachedTerms;
    auto rowWeight = [&](Real fluxAbsSum, Real recombination, Real impact) {
        const Real sourceScale = std::max(std::abs(recombination), std::abs(impact));
        if (sourceScale < cfg.minSourceScale ||
            sourceScale < cfg.fluxFraction * std::abs(fluxAbsSum)) {
            return 1.0;
        }
        const Real scale = std::max(sourceScale, cfg.scaleFloor);
        return std::clamp(1.0 / scale, cfg.minWeight, cfg.maxWeight);
    };

    for (int i = 0; i < N; ++i) {
        const Index node = static_cast<Index>(i);
        if (bcs.phin.find(node) == bcs.phin.end()) {
            const auto& term = terms[node];
            weights(N + i) = rowWeight(
                term.electronFluxAbsSum,
                term.electronRecombination,
                term.electronImpact);
        }
        if (bcs.phip.find(node) == bcs.phip.end()) {
            const auto& term = terms[node];
            weights(2 * N + i) = rowWeight(
                term.holeFluxAbsSum,
                term.holeRecombination,
                term.holeImpact);
        }
    }
    return weights;
}

SparseMatrixd leftScaleRows(const SparseMatrixd& matrix, const VectorXd& weights)
{
    SparseMatrixd scaled = matrix;
    for (int outer = 0; outer < scaled.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator entry(scaled, outer); entry; ++entry)
            entry.valueRef() *= weights(entry.row());
    }
    return scaled;
}

VectorXd sparseRowL2Norms(const SparseMatrixd& matrix)
{
    VectorXd squared = VectorXd::Zero(matrix.rows());
    for (int outer = 0; outer < matrix.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator entry(matrix, outer); entry; ++entry)
            squared(entry.row()) += entry.value() * entry.value();
    }
    return squared.cwiseSqrt();
}

VectorXd sparseColumnL2Norms(const SparseMatrixd& matrix)
{
    VectorXd squared = VectorXd::Zero(matrix.cols());
    for (int outer = 0; outer < matrix.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator entry(matrix, outer); entry; ++entry)
            squared(entry.col()) += entry.value() * entry.value();
    }
    return squared.cwiseSqrt();
}

Real positiveNormSpread(const VectorXd& norms)
{
    Real minimum = std::numeric_limits<Real>::infinity();
    Real maximum = 0.0;
    for (int i = 0; i < norms.size(); ++i) {
        const Real value = norms(i);
        if (!std::isfinite(value) || value <= 0.0)
            continue;
        minimum = std::min(minimum, value);
        maximum = std::max(maximum, value);
    }
    return std::isfinite(minimum) && minimum > 0.0 ? maximum / minimum : 0.0;
}

TwoSidedL2EquilibratedSystem twoSidedL2Equilibrate(
    const SparseMatrixd& matrix,
    const VectorXd& rhs)
{
    TwoSidedL2EquilibratedSystem result;
    result.rowScale = VectorXd::Ones(matrix.rows());
    const VectorXd rowNorms = sparseRowL2Norms(matrix);
    for (int row = 0; row < rowNorms.size(); ++row) {
        if (std::isfinite(rowNorms(row)) && rowNorms(row) > 0.0)
            result.rowScale(row) = 1.0 / rowNorms(row);
    }

    result.matrix = leftScaleRows(matrix, result.rowScale);
    result.rhs = rhs.cwiseProduct(result.rowScale);
    result.columnScale = VectorXd::Ones(matrix.cols());
    const VectorXd columnNorms = sparseColumnL2Norms(result.matrix);
    for (int column = 0; column < columnNorms.size(); ++column) {
        if (std::isfinite(columnNorms(column)) && columnNorms(column) > 0.0)
            result.columnScale(column) = 1.0 / columnNorms(column);
    }
    for (int outer = 0; outer < result.matrix.outerSize(); ++outer) {
        for (SparseMatrixd::InnerIterator entry(result.matrix, outer); entry; ++entry)
            entry.valueRef() *= result.columnScale(entry.col());
    }
    result.matrix.makeCompressed();
    return result;
}

static VectorXd solveConditionedSystem(const SparseMatrixd& matrix, const VectorXd& rhs,
                                       const NewtonConfig& cfg, LinearSolver& solver)
{
    if (cfg.linearEquilibration.mode != "l2_row_column")
        return solver.solve(matrix, rhs);
    ScopedPerformanceTimer timer("newton.linear_l2_row_column");
    const auto equilibrated = twoSidedL2Equilibrate(matrix, rhs);
    return solver.solve(equilibrated.matrix, equilibrated.rhs)
        .cwiseProduct(equilibrated.columnScale).eval();
}

VectorXd solveNewtonLinearSystem(const SparseMatrixd& J, const VectorXd& residual,
                                const VectorXd& rowWeights, const NewtonConfig& cfg,
                                LinearSolver& solver)
{
    if (cfg.continuityRowScaling.enabled) {
        ScopedPerformanceTimer timer("newton.linear_row_scaling");
        return solveConditionedSystem(leftScaleRows(J, rowWeights),
                                      (-residual.cwiseProduct(rowWeights)).eval(), cfg, solver);
    }
    return solveConditionedSystem(J, -residual, cfg, solver);
}

VectorXd refineNewtonStep(const SparseMatrixd& J, const VectorXd& residual,
                          const VectorXd& rowWeights, const NewtonConfig& cfg,
                          LinearSolver& solver, VectorXd step, CorrectionPolicy policy)
{
    if (cfg.linearRefinementIterations <= 0)
        return step;
    ScopedPerformanceTimer timer("newton.linear_refinement");
    const VectorXd weights = cfg.continuityRowScaling.enabled
        ? rowWeights : VectorXd::Ones(residual.size());
    const auto correction = [&](const SparseMatrixd& matrix, const VectorXd& rhs) -> VectorXd {
        if (policy == CorrectionPolicy::Reequilibrated)
            return solveConditionedSystem(matrix, rhs, cfg, solver);
        return solver.solve(matrix, rhs);
    };
    return linear_refinement::refineWithSolve(J, residual, weights,
        std::move(step), correction, cfg.linearRefinementIterations,
        [](int, const VectorXd&, const linear_refinement::Defect&) {});
}

} // namespace newton_detail

} // namespace vela
