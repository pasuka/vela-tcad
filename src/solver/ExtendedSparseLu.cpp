#include "vela/solver/ExtendedSparseLu.h"
#include "vela/solver/LinearSolveTrace.h"
#include "vela/solver/LinearSystemSample.h"
#include "vela/core/PerformanceProfiler.h"

#include "vela/solver/SparseLuFactors.h"
#include "vela/solver/detail/ExtendedLinearPolicy.h"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace vela {

struct ExtendedSparseLu::Impl {
    detail::SparseLuFactors<long double> solver;
    std::unique_ptr<ExtendedSparseMatrix> sample;
};

ExtendedSparseLu::ExtendedSparseLu()
    : impl_(std::make_unique<Impl>())
{
    if (std::numeric_limits<long double>::digits <= std::numeric_limits<double>::digits)
        throw std::runtime_error("Extended SparseLU requires long double wider than double");
}

ExtendedSparseLu::ExtendedSparseLu(const ExtendedSparseMatrix& matrix)
    : ExtendedSparseLu()
{
    if (matrix.rows() == 0 || matrix.rows() != matrix.cols())
        throw std::invalid_argument("Invalid extended SparseLU matrix dimensions");
    for (Eigen::Index col = 0; col < matrix.outerSize(); ++col)
        for (ExtendedSparseMatrix::InnerIterator entry(matrix, col); entry; ++entry)
            if (!std::isfinite(entry.value()))
                throw std::invalid_argument("Nonfinite extended SparseLU coefficient");

    if (LinearSystemSample::matching(matrix.rows()))
        impl_->sample = std::make_unique<ExtendedSparseMatrix>(matrix);
    const auto compute = [&](const ExtendedSparseMatrix& input) {
        if (activePerformanceProfiler()) {
            analyzePattern(input);
            factorize(input);
        } else {
            detail::panel::Scope panels(detail::ExtendedLinearScope::factorPanels());
            impl_->solver.compute(input);
        }
    };
    if (matrix.isCompressed()) {
        compute(matrix);
    } else {
        ExtendedSparseMatrix compressed = matrix;
        compressed.makeCompressed();
        compute(compressed);
    }
    if (impl_->solver.info() != Eigen::Success)
        throw std::runtime_error("Extended SparseLU factorization failed: " +
                                 impl_->solver.lastErrorMessage());
}

ExtendedSparseLu::~ExtendedSparseLu() = default;

void ExtendedSparseLu::analyzePattern(const ExtendedSparseMatrix& matrix)
{
    ScopedPerformanceTimer timer("slot.extended.sparselu.symbolic");
    impl_->solver.analyzePattern(matrix);
}

void ExtendedSparseLu::factorize(const ExtendedSparseMatrix& matrix)
{
    ScopedPerformanceTimer timer("slot.extended.sparselu.numeric");
    if (LinearSystemSample::matching(matrix.rows()))
        impl_->sample = std::make_unique<ExtendedSparseMatrix>(matrix);
    else
        impl_->sample.reset();
    detail::panel::Scope panels(detail::ExtendedLinearScope::factorPanels());
    impl_->solver.factorize(matrix);
    if (impl_->solver.info() != Eigen::Success)
        throw std::runtime_error("Extended SparseLU factorization failed: " +
                                 impl_->solver.lastErrorMessage());
}

ExtendedVector ExtendedSparseLu::solve(const ExtendedVector& rhs) const
{
    if (rhs.size() != impl_->solver.rows() || !rhs.allFinite())
        throw std::invalid_argument("Invalid extended SparseLU RHS");
    ScopedPerformanceTimer timer("slot.extended.sparselu.solve");
    ExtendedVector direction = impl_->solver.solve(rhs);
    if (impl_->solver.info() != Eigen::Success || !direction.allFinite())
        throw std::runtime_error("Extended SparseLU solve failed or produced a nonfinite solution");
    if (auto* sample = LinearSystemSample::matching(rhs.size()); sample && impl_->sample)
        sample->record(*impl_->sample, rhs, direction);
    // Promoted double solves already count at LinearSolver::solve. Only the
    // native stage owns these dispatches, including repeated RHS solves.
    if (auto* trace = LinearSolveTrace::active(); trace && detail::ExtendedLinearScope::current)
        ++trace->completed["sparse_lu"];
    return direction;
}

ExtendedVector solveExtendedSparseLu(const ExtendedSparseMatrix& matrix,
                                    const ExtendedVector& rhs)
{
    return ExtendedSparseLu(matrix).solve(rhs);
}

} // namespace vela
