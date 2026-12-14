#pragma once

#include "vela/solver/ExtendedSparseLu.h"
#include <span>
#include <optional>
#include <vector>

namespace vela {

namespace detail {
template<class Scalar> struct BorderedLoadLineSystem;
}

struct ExtendedBorderedDirection {
    ExtendedVector update;
    Eigen::Index factoredDimension;
    long double backwardErrorBeforeRestoration;
    long double backwardError;
    long double scaledResidualInfinityNorm;
    Eigen::Index worstBackwardRow;
    long double rawScaledResidualInfinityNorm;
};

enum class ExtendedLinearDefectMethod { mp100, eft };

struct ExtendedLinearAccuracyGoal {
    long double backwardError, scaledDefect;
};

/// Stage-local factors may precondition a new linear system on the same coordinates.
struct ExtendedBorderedFactorCache {
    std::optional<ExtendedSparseLu> factors;
    std::vector<int> retained;
    ExtendedVector rowScale, columnScale;
    std::size_t factorizations = 0;
    std::size_t acceptedReuses = 0;
};

/// Factor the scaled system, refine against the original matrix and recover
/// the physical coordinates without narrowing. Independent retained rows
/// remain in the factorization and are restored before auditing the result.
ExtendedBorderedDirection solveExtendedBorderedSystem(
    const detail::BorderedLoadLineSystem<long double>& system,
    const std::vector<int>& eliminatedRows,
    std::span<const int> retainedIndependentRows,
    int refinementCorrections,
    std::optional<ExtendedLinearAccuracyGoal> goal = {},
    ExtendedLinearDefectMethod defectMethod = ExtendedLinearDefectMethod::mp100,
    std::span<const int> coupledRestorationRows = {},
    ExtendedBorderedFactorCache* cache = nullptr);

} // namespace vela
