#pragma once

#include "vela/core/Types.h"
#include "vela/solver/ConstraintElimination.h"

#include <Eigen/OrderingMethods>
#include "vela/solver/SparseLuFactors.h"
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace vela {
namespace detail { class DirectBackend; struct LinearBackend; }

/// Rank-revealing sparse direct fallback for bordered systems whose principal
/// device block may be singular. Returns false instead of throwing when Eigen
/// cannot factor or solve the matrix.
bool solveSparseQrSystem(const SparseMatrixd& A,
                         const VectorXd& b,
                         VectorXd& x) noexcept;

/// Solve with SuiteSparse UMFPACK when Vela was configured with that optional
/// backend. Returns false when the backend is unavailable or the solve fails.
bool solveUmfPackSystem(const SparseMatrixd& A,
                        const VectorXd& b,
                        VectorXd& x) noexcept;

/// Rank-revealing SuiteSparseQR solve for large sparse bordered systems.
bool solveSpqrSystem(const SparseMatrixd& A,
                     const VectorXd& b,
                     VectorXd& x) noexcept;

/**
 * @brief Sparse linear solver with reusable direct-backend analysis.
 *
 * Experimental backend override: set the environment variable
 * VELA_LINEAR_SOLVER to one of "sparselu", "sparseqr",
 * "umfpack", "sparselu_metis", "umfpack_metis", "mumps", "mumps_metis",
 * "superlu_mt", "superlu_mt_metis", "strumpack", "bicgstab_ilut",
 * "gmres_ilut", "sparselu_long_double", or "simplicial_ldlt".
 * "sparselu_long_double" promotes assembled binary64 inputs to long double
 * for Eigen factorisation and solve, then rounds the direction back to double.
 * It requires a wider long double, caches unchanged factors, and is not full
 * extended-precision assembly or nonlinear state storage.
 * "sparselu_eliminated", "sparselu_eliminated_long_double",
 * "umfpack_eliminated" and "pardiso_mkl_eliminated" are opt-in
 * affine diagonal-singleton elimination backends. Vendor reduced solvers retain
 * identical-matrix factors for residual correction; Eigen alternate paths do not. All
 * correct RHS in long double, round to double, solve the free system and lift.
 * "pardiso_mkl_eliminated_keep_psi" and "sparselu_eliminated_keep_psi"
 * explicitly require three equal contiguous [psi, phin, phip] nodal blocks.
 * They retain all first-block equations and eliminate only carrier singleton
 * constraints. They must not be used for interleaved or other block layouts.
 * Optional direct backends retain symbolic
 * and identical-value numeric factors; the other alternate backends do not.
 */
class LinearSolver {
public:
    /// Available direct backends in preference order: UMFPACK, SparseLU,
    /// STRUMPACK, MUMPS, SuperLU_MT. SparseLU is always available.
    static std::vector<std::string> availableDirectBackends();
    /// Explicit environment override, otherwise the first available backend.
    static std::string selectedBackend();
    /// Empty selects selectedBackend(); a failed solve never changes backends.
    explicit LinearSolver(const std::string& backend = "");
    ~LinearSolver();
    const std::string& backend() const noexcept { return backend_; }
    /**
     * @brief Solve the linear system A * x = b.
     *
     * Prescribed diagonal rows are eliminated by default, with the full RHS
     * correction and back-substitution. The returned vector retains A.rows().
     * Reuses Eigen's symbolic analysis when consecutive reduced solves have the same
     * sparse structure. Numerical factorisation is repeated when coefficient
     * values change; an identical matrix reuses its factors for a new RHS.
     *
     * @throws std::invalid_argument if dimensions are inconsistent.
     * @throws std::runtime_error if the analysis, factorisation, or solve fails.
     */
    VectorXd solve(const SparseMatrixd& A, const VectorXd& b);
    /// Prescribed rows identified before a coordinate transformation or border.
    /// Preserves their affine coupling, RHS correction and full back-substitution.
    VectorXd solve(const SparseMatrixd& A, const VectorXd& b,
                   const std::vector<int>& constraintRows);
    /// Enabled by default; VELA_CONSTRAINT_ELIMINATION=0 selects the full solve.
    bool constraintEliminationEnabled() const noexcept { return eliminateConstraints_; }
    void setConstraintElimination(bool enabled) noexcept;
    Eigen::Index lastReducedDimension() const noexcept { return lastReducedDimension_; }

    /**
     * @brief Clear the cached sparse pattern and force re-analysis next solve.
     */
    void clearPatternCache();
    /// Force fresh numerical factorization while retaining symbolic analysis.
    void clearNumericCache();

    /**
     * @brief Number of symbolic pattern analyses performed by this instance.
     *
     * Counts backend analyses of the reduced matrix. An all-prescribed system
     * needs no factorization. This does not count numerical factorisations.
     */
    std::size_t patternAnalysisCount() const noexcept;

private:
    struct UmfPackState;
    bool eliminateConstraints_ = true;
    Eigen::Index lastReducedDimension_ = 0;
    VectorXd solveUnreduced(const SparseMatrixd& A, const VectorXd& b);
    VectorXd solveReduced(const SparseMatrixd& original, const VectorXd& rhs,
                          const ConstraintReduction& reduced);
    std::string backend_;
    const detail::LinearBackend* dispatch_;
    void validateInput(const SparseMatrixd&, const VectorXd&);
    LinearSolver& reducedSolver();
    std::string captureDirectory_;
    /// VELA_LINEAR_FACTOR_STATISTICS=0 disables optional factor diagnostics.
    bool factorStatistics_ = true;
    std::unique_ptr<UmfPackState> umfpack_;
    std::unique_ptr<detail::DirectBackend> direct_;
    std::unique_ptr<LinearSolver> eliminatedDirect_;
    void createDirectBackend();
    VectorXd solveDirect(const SparseMatrixd& A, const VectorXd& b);
    VectorXd solveUmfPack(const SparseMatrixd& A, const VectorXd& b);
    using StorageIndex = SparseMatrixd::StorageIndex;
#if defined(VELA_SPARSELU_ORDERING_AMD)
    using SparseLUOrdering = Eigen::AMDOrdering<StorageIndex>;
#else
    using SparseLUOrdering = Eigen::COLAMDOrdering<StorageIndex>;
#endif

    bool patternMatches(const SparseMatrixd& A) const;
    void cachePattern(const SparseMatrixd& A);
    enum class Reuse { None, Pattern, Factors };
    Reuse reuseFor(const SparseMatrixd& A) const;
    /// True when `A` is bit-for-bit the matrix of the retained factorisation.
    bool valuesMatchFactorization(const SparseMatrixd& A) const;
    void cacheFactorizationValues(const SparseMatrixd& A);

    detail::SparseLuFactors<Real, SparseLUOrdering> solver_;
    bool hasAnalyzedPattern_ = false;
    Eigen::Index cachedRows_ = 0;
    Eigen::Index cachedCols_ = 0;
    std::size_t cachedNonZeros_ = 0;
    std::vector<StorageIndex> cachedOuterStarts_;
    std::vector<StorageIndex> cachedInnerIndices_;
    /// Values of the matrix whose numeric factorisation `solver_` still holds.
    std::vector<double> cachedValues_;
    bool hasFactorization_ = false;
    std::size_t patternAnalysisCount_ = 0;
};

} // namespace vela
