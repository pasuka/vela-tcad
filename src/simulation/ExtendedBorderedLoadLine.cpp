#include "vela/simulation/ExtendedBorderedLoadLine.h"
#include "vela/core/PerformanceProfiler.h"

#include "vela/simulation/BorderedLoadLineSystem.h"
#include "vela/solver/ConstraintElimination.h"
#include "vela/solver/detail/ExtendedLinearPolicy.h"
#include "vela/solver/LinearRefinement.h"
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace vela {
namespace {

ExtendedBorderedDirection solveWithAvailableFactors(
    const detail::BorderedLoadLineSystem<long double>& system,
    const std::vector<int>& eliminatedRows,
    std::span<const int> retainedIndependentRows,
    int refinementCorrections,
    std::optional<ExtendedLinearAccuracyGoal> goal,
    ExtendedLinearDefectMethod defectMethod,
    std::span<const int> coupledRestorationRows,
    ExtendedBorderedFactorCache* cache, bool& reused)
{
    ScopedPerformanceTimer timer("slot.extended.bordered_linear_total");
    const auto size = system.rawAugmented.rows();
    const bool directAssembly = !system.hasExplicitScaledMatrix();
    if (size <= 0 || (!directAssembly &&
            (system.augmented.rows() != size || system.augmented.cols() != size)) ||
        system.rawAugmented.cols() != size ||
        system.rawRhs.size() != size || system.rhs.size() != size ||
        system.rowScale.size() != size || system.columnScale.size() != size ||
        !system.rowScale.allFinite() || !system.columnScale.allFinite() ||
        (system.rowScale.array() <= 0).any() || (system.columnScale.array() <= 0).any() ||
        refinementCorrections < 0)
        throw std::invalid_argument("Invalid extended bordered system");

    auto reduced = directAssembly
        ? assembleScaledConstraintSystem(system.rawAugmented, system.rhs, system.rowScale,
                                         system.columnScale, eliminatedRows)
        : reduceLinearConstraints(system.augmented, system.rhs, eliminatedRows);
    const auto dimension = reduced.matrix.rows();
    std::optional<ExtendedSparseLu> localFactors;
    ExtendedSparseLu* factors = nullptr;
    ExtendedVector rowRatio, columnRatio;
    if (dimension > 0 && cache) {
        if (cache->factors && cache->retained == reduced.kept) {
            rowRatio.resize(dimension);
            columnRatio.resize(dimension);
            for (Eigen::Index i = 0; i < dimension; ++i) {
                const auto row = reduced.kept[i];
                rowRatio[i] = cache->rowScale[row] / system.rowScale[row];
                columnRatio[i] = cache->columnScale[row] / system.columnScale[row];
            }
            reused = rowRatio.allFinite() && columnRatio.allFinite() &&
                (rowRatio.array() > 0).all() && (columnRatio.array() > 0).all();
        }
        if (!reused) {
            cache->factors.emplace(reduced.matrix);
            cache->retained = reduced.kept;
            cache->rowScale = system.rowScale;
            cache->columnScale = system.columnScale;
            ++cache->factorizations;
        }
        factors = &*cache->factors;
    } else if (dimension > 0) {
        localFactors.emplace(reduced.matrix);
        factors = &*localFactors;
    }
    const auto recoverDirection = [&](const BasicConstraintReduction<long double>& reduction) {
        ExtendedVector reducedDirection;
        if (reused) {
            // Apply the previous factors in their original row and column units.
            const ExtendedVector rhs = reduction.rhs.cwiseProduct(rowRatio);
            if (!rhs.allFinite())
                throw std::runtime_error("Nonfinite right-hand side for reused extended factors");
            reducedDirection = factors->solve(rhs);
            reducedDirection.array() *= columnRatio.array();
        } else if (factors) {
            reducedDirection = factors->solve(reduction.rhs);
        }
        ExtendedVector unscaled = reduction.recover(reducedDirection).cwiseProduct(system.columnScale);
        return unscaled;
    };

    auto direction = recoverDirection(reduced);
    const ExtendedVector residual = -system.rawRhs;
    std::optional<ExtendedSparseLu> restorationFactors;
    ExtendedSparseMatrix restorationMatrix;
    std::vector<int> restorationConstraints;
    if (!coupledRestorationRows.empty()) {
        const auto count = std::ssize(coupledRestorationRows);
        std::vector<int> local(size, -1);
        for (Eigen::Index i = 0; i < count; ++i) {
            const auto row = coupledRestorationRows[i];
            if (row < 0 || row >= size || local[row] >= 0)
                throw std::invalid_argument("Invalid extended restoration row");
            local[row] = static_cast<int>(i);
        }
        for (const auto row : eliminatedRows)
            if (local[row] >= 0)
                restorationConstraints.push_back(local[row]);
        std::vector<Eigen::Triplet<long double>> terms;
        for (Eigen::Index i = 0; i < count; ++i)
            for (ExtendedSparseMatrix::InnerIterator term(system.augmented, coupledRestorationRows[i]); term; ++term)
                if (local[term.row()] >= 0)
                    terms.emplace_back(local[term.row()], i, term.value());
        restorationMatrix.resize(count, count);
        restorationMatrix.setFromTriplets(terms.begin(), terms.end());
        const ExtendedVector zero = ExtendedVector::Zero(count);
        const auto localSystem = reduceLinearConstraints(restorationMatrix, zero, restorationConstraints);
        if (localSystem.matrix.rows() > 0)
            restorationFactors.emplace(localSystem.matrix);
    }
    std::optional<linear_refinement::PreparedMpDefect<long double>> preparedDefect;
    if (defectMethod == ExtendedLinearDefectMethod::mp100 &&
        (!retainedIndependentRows.empty() || (!goal && refinementCorrections > 0)))
        preparedDefect.emplace(system.rawAugmented);
    auto* const linear = detail::ExtendedLinearScope::current;
    const auto evaluateDefect = [&] {
        if (reused && !direction.allFinite())
            throw std::runtime_error("Nonfinite direction from reused extended factors");
        ScopedPerformanceTimer defectTimer("slot.extended.linear_defect");
        if (defectMethod == ExtendedLinearDefectMethod::eft) {
            if (linear) ++linear->eftEvaluations;
            return linear_refinement::extendedEftDefect(system.rawAugmented, residual, direction);
        }
        if (preparedDefect)
            return preparedDefect->evaluate(residual, direction);
        return linear_refinement::computeHighPrecisionDefect(system.rawAugmented, residual, direction);
    };
    auto defect = evaluateDefect();
    auto before = defect.backwardMax;
    const auto restore = [&] {
        before = defect.backwardMax;
        if (!retainedIndependentRows.empty()) {
            // The full raw-system audit remains valid for an exactly unchanged direction.
            const bool changed = restoreIndependentConstraintRows(
                system.rawAugmented, system.rawRhs, retainedIndependentRows, direction);
            if (!changed && linear && linear->policy.reuseEft && defectMethod == ExtendedLinearDefectMethod::eft)
                ++linear->eftReuses;
            else
                defect = evaluateDefect();
        }
        if (!coupledRestorationRows.empty()) {
            // Solve for a correction from the accurate full-system defect.
            // Rebuilding an absolute block RHS would round away low bits
            // shared by the carrier and contact terms before the block solve.
            ExtendedVector blockRhs(coupledRestorationRows.size());
            for (Eigen::Index i = 0; i < blockRhs.size(); ++i) {
                const auto row = coupledRestorationRows[i];
                blockRhs[i] = -defect.values[row] * system.rowScale[row];
            }
            const auto block = reduceLinearConstraints(restorationMatrix, blockRhs, restorationConstraints);
            const auto restored = block.recover(restorationFactors ? restorationFactors->solve(block.rhs)
                                                                  : ExtendedVector{});
            for (Eigen::Index i = 0; i < blockRhs.size(); ++i) {
                const auto row = coupledRestorationRows[i];
                direction[row] += restored[i] * system.columnScale[row];
            }
            defect = evaluateDefect();
        }
    };
    const auto scaledDefect = [&](long double raw) {
        if (!goal || coupledRestorationRows.empty() || raw <= goal->scaledDefect)
            return raw;
        // A stored direction coordinate represents an interval of half an
        // ulp. Audit the defect outside the row-wise image of those intervals.
        // The componentwise backward error is still checked without allowance.
        ExtendedVector rounding = ExtendedVector::Zero(size);
        for (Eigen::Index col = 0; col < size; ++col) {
            const auto magnitude = std::abs(direction[col]);
            const auto spacing = std::nextafter(magnitude, std::numeric_limits<long double>::infinity()) -
                magnitude;
            if (!std::isfinite(spacing))
                return raw;
            for (ExtendedSparseMatrix::InnerIterator entry(system.rawAugmented, col); entry; ++entry)
                rounding[entry.row()] += std::abs(entry.value()) * (spacing / 2.L);
        }
        if (!rounding.allFinite())
            return raw;
        return ((defect.values.cwiseAbs() - rounding).cwiseMax(0.L))
            .cwiseProduct(system.rowScale).maxCoeff();
    };
    const auto rawScaledDefect = [&] {
        return defect.values.cwiseProduct(system.rowScale).cwiseAbs().maxCoeff();
    };
    auto correctionBudget = reused ? std::max(refinementCorrections, 12) : refinementCorrections;
    if (goal && !coupledRestorationRows.empty())
        correctionBudget = std::max(correctionBudget, 16);
    for (int iteration = 0; ; ++iteration) {
        if (goal || iteration == correctionBudget)
            restore();
        if (iteration == correctionBudget ||
            (goal && defect.backwardMax <= goal->backwardError &&
             scaledDefect(rawScaledDefect()) <= goal->scaledDefect))
            break;
        const ExtendedVector correctionRhs = -defect.values.cwiseProduct(system.rowScale);
        if (directAssembly) {
            reduced.replaceRhs(correctionRhs);
            direction += recoverDirection(reduced);
        } else {
            const auto correction = reduceLinearConstraints(system.augmented, correctionRhs, eliminatedRows);
            direction += recoverDirection(correction);
        }
        defect = evaluateDefect();
    }
    const auto rawMaximum = rawScaledDefect();
    const auto maximum = scaledDefect(rawMaximum);
    if (!std::isfinite(rawMaximum) || !std::isfinite(maximum))
        throw std::runtime_error("Nonfinite extended bordered scaled residual");
    if (!reused && goal && (defect.backwardMax > goal->backwardError || maximum > goal->scaledDefect))
        linear_refinement::exportFailedSystem(system.rawAugmented, system.rawRhs, direction,
                                               system.rowScale, system.columnScale, defect);
    Eigen::Index worstRow = -1;
    defect.componentwiseBackwardErrors.maxCoeff(&worstRow);
    return {std::move(direction), dimension, before, defect.backwardMax, maximum, worstRow, rawMaximum};
}

} // namespace

ExtendedBorderedDirection solveExtendedBorderedSystem(
    const detail::BorderedLoadLineSystem<long double>& system,
    const std::vector<int>& eliminatedRows,
    std::span<const int> retainedIndependentRows,
    int refinementCorrections,
    std::optional<ExtendedLinearAccuracyGoal> goal,
    ExtendedLinearDefectMethod defectMethod,
    std::span<const int> coupledRestorationRows,
    ExtendedBorderedFactorCache* cache)
{
    if (!goal)
        cache = nullptr;
    const auto solve = [&](bool& reused) {
        return solveWithAvailableFactors(system, eliminatedRows, retainedIndependentRows, refinementCorrections,
                                         goal, defectMethod, coupledRestorationRows, cache, reused);
    };
    bool reused = false;
    try {
        auto result = solve(reused);
        if (!reused)
            return result;
        if (result.backwardError <= goal->backwardError && result.scaledResidualInfinityNorm <= goal->scaledDefect) {
            ++cache->acceptedReuses;
            return result;
        }
    } catch (const std::runtime_error&) {
        if (!reused)
            throw;
    }
    // Refactor the current system whenever the old factors fail its audit.
    cache->factors.reset();
    reused = false;
    return solve(reused);
}

} // namespace vela
