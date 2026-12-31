#pragma once

#include "vela/core/Types.h"
#include "vela/numerics/ExpansionProductSum.h"
#include "vela/solver/GummelSolver.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace vela::population {

// Both Newton paths solve J dx = -F after applying their own column scaling.
// Reject an invalid tangent before modifying it. In particular, std::max alone
// can silently discard a NaN when the same row has another finite entry.
inline bool equilibrateRows(SparseMatrixd& jacobian, const VectorXd& residual, VectorXd& rhs,
                            VectorXd* retainedScale = nullptr)
{
    const auto n = jacobian.rows();
    if (!n || jacobian.cols() != n || residual.size() != n || !residual.allFinite())
        return false;
    VectorXd scale = VectorXd::Zero(n);
    for (int col = 0; col < jacobian.outerSize(); ++col) {
        for (SparseMatrixd::InnerIterator it(jacobian,col); it; ++it) {
            if (!std::isfinite(it.value())) return false;
            scale[it.row()] = std::max(scale[it.row()], std::abs(it.value()));
        }
    }
    if ((scale.array() <= 0.).any()) return false;
    rhs = -residual.cwiseQuotient(scale);
    if (!rhs.allFinite()) return false;
    for (int col = 0; col < jacobian.outerSize(); ++col)
        for (SparseMatrixd::InnerIterator it(jacobian,col); it; ++it)
            it.valueRef() /= scale[it.row()];
    if (retainedScale)
        *retainedScale = std::move(scale);
    return true;
}

// Keep the product error as well as the rounding error of the sum. Callers
// own the damping policy and any projection of nonpositive free carriers.
inline experimental::ExpansionCoefficient correctedCoordinate(
    Real high, Real low, Real step, Real multiplier)
{
    experimental::ExpansionProductSum sum;
    sum.add(high);
    sum.add(low);
    sum.addProduct(step, multiplier);
    return sum.parts();
}

// A physical potential in volts with a low part and a packed normalized
// potential are mutually exclusive representations in the state archive.
inline void storePhysicalState(DDSolution& solution, const Eigen::Ref<const VectorXd>& psi,
                               VectorXd low)
{
    const auto n = psi.size();
    if (solution.stateVariables != "potential_density" || !n ||
        solution.n.size() != n || solution.p.size() != n || low.size() != 3*n ||
        !psi.allFinite() || !low.allFinite())
        throw std::invalid_argument("Invalid compensated density state");
    solution.psi = psi;
    solution.populationPsi.resize(0);
    solution.populationPotentialScale_V = 0.;
    solution.populationLow = std::move(low);
}

} // namespace vela::population
