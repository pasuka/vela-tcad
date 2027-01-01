#pragma once

#include "vela/solver/CompensatedPopulation.h"
#include "vela/solver/LinearSolver.h"
#include <stdexcept>
#include <vector>

namespace vela::population {

// Callers own column scales and the physical update. Reuse requires BOTH
// the already equilibrated matrix and the row scales from that same point.
inline VectorXd solveCorrection(LinearSolver& linear, SparseMatrixd& tangent,
                                const VectorXd& residual,
                                const std::vector<int>& prescribed = {},
                                VectorXd* rowScale = nullptr, bool reuse = false)
{
    VectorXd rhs;
    if (reuse) {
        if (!rowScale || rowScale->size() != residual.size() ||
            tangent.rows() != residual.size() || tangent.cols() != residual.size() ||
            !rowScale->allFinite() || (rowScale->array() <= 0.).any())
            throw std::invalid_argument("Missing or invalid compensated tangent scales");
        rhs = -residual.cwiseQuotient(*rowScale);
        if (!rhs.allFinite())
            throw std::runtime_error("Nonfinite compensated chord RHS");
    } else if (!equilibrateRows(tangent, residual, rhs, rowScale)) {
        throw std::runtime_error("invalid compensated population Jacobian row");
    }
    for (int row : prescribed)
        rhs[row] = 0.;
    return prescribed.empty() ? linear.solve(tangent, rhs) : linear.solve(tangent, rhs, prescribed);
}

} // namespace vela::population
