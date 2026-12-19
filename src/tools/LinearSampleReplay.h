#pragma once

#include "LinearReplaySystem.h"
#include "vela/solver/ExtendedSparseLu.h"
#include "vela/solver/LinearRefinement.h"
#include "../solver/LinearBackend.h"
#include <iomanip>
#include <locale>
#include <sstream>
#include <type_traits>

namespace {

// Read exactly the coordinates produced by LinearSystemSample. Prescribed
// rows may already have been removed, so no block layout can be inferred.
template<class Scalar>
struct Sample {
    using Matrix = Eigen::SparseMatrix<Scalar>;
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    Matrix matrix;
    Vector rhs, reference;
    std::string source;

    explicit Sample(const std::filesystem::path& dir) {
        std::ifstream manifest(dir / "sample.json");
        const auto info = Json::parse(manifest);
        source = info.at("backend").get<std::string>();
        constexpr int bits = std::numeric_limits<Scalar>::digits;
        require(info.at("rows").is_number_integer() && info.at("nnz").is_number_integer()
                && info.at("mantissa_bits").is_number_integer(), "Invalid sample metadata");
        require(info.at("coordinates") == "linear_solver_input" && info.at("mantissa_bits") == bits,
                "Sample coordinates or precision do not match the requested replay");
        const auto* policy = vela::detail::findLinearBackend(source);
        const bool promoted = policy && policy->promoted();
        require(std::is_same_v<Scalar, double> ? policy != nullptr : (bits > 53 && source == "extended_sparselu"),
                "Invalid backend for sampled precision");
        if (info.contains("precision_mode") || info.contains("backend_mantissa_bits")) {
            const auto& width = info.at("backend_mantissa_bits");
            require(info.at("precision_mode") == (promoted ? "promoted" : "native") &&
                    width.is_number_integer() &&
                    (promoted ? (width == 64 || width == 113) : width == bits),
                    "Inconsistent sample precision metadata");
        }

        std::ifstream entries(dir / "matrix.mtx");
        entries.imbue(std::locale::classic());
        std::string line;
        std::getline(entries, line);
        require(line == "%%MatrixMarket matrix coordinate real general", "Invalid matrix header");
        int n, cols, nnz;
        require((entries >> n >> cols >> nnz) && n > 0 && cols == n && nnz >= n &&
                n <= 100000 && nnz <= 10000000 && info.at("rows") == n && info.at("nnz") == nnz,
                "Invalid sample dimensions");
        matrix.resize(n,n);
        matrix.reserve(nnz);
        int previousCol = 0, previousRow = 0;
        bool populatedColumn = false;
        std::vector<bool> populated(n, false);
        for (int k = 0; k < nnz; ++k) {
            int i, j;
            Scalar value;
            require((entries >> i >> j >> value) && i > 0 && i <= n && j > 0 && j <= n &&
                    std::isfinite(value) && (j > previousCol || (j == previousCol && i > previousRow)),
                    "Invalid or unordered sparse entry");
            if (j != previousCol) {
                require(j == previousCol + 1 && (j == 1 || populatedColumn), "Empty matrix column");
                populatedColumn = false;
                matrix.startVec(j-1);
            }
            matrix.insertBack(i-1,j-1) = value;
            if (value != 0) {
                populated[i-1] = true;
                populatedColumn = true;
            }
            previousCol = j;
            previousRow = i;
        }
        require(previousCol == n && populatedColumn, "Empty matrix column");
        require(std::find(populated.begin(), populated.end(), false) == populated.end(), "Empty matrix row");
        require((entries >> std::ws).eof(), "Trailing matrix data");
        matrix.finalize();

        std::ifstream vectors(dir / "vectors.csv");
        vectors.imbue(std::locale::classic());
        std::getline(vectors, line);
        require(line == "rhs,direction", "Invalid vector header");
        rhs.resize(n);
        reference.resize(n);
        for (int i = 0; i < n; ++i) {
            char comma;
            require(static_cast<bool>(std::getline(vectors, line)), "Missing vector row");
            std::istringstream row(line);
            row.imbue(std::locale::classic());
            require((row >> rhs[i] >> comma >> reference[i]) && comma == ',' && (row >> std::ws).eof(),
                    "Invalid vector row");
        }
        require((vectors >> std::ws).eof() && rhs.allFinite() && reference.allFinite(),
                "Nonfinite or trailing vector data");
    }

    template<class Solve>
    Json replay(Solve solve, int workingBits) const {
        const Vector x = solve(rhs);
        const Vector twice = solve(2*rhs);
        require(x.allFinite() && twice.allFinite(), "Nonfinite replay direction");
        const Scalar xNorm = x.template lpNorm<Eigen::Infinity>();
        const Scalar repeat = (twice/2-x).template lpNorm<Eigen::Infinity>();
        require(repeat <= Scalar(1e-10)*xNorm, "Changed RHS did not scale the solution");

        const auto defect = linear_refinement::computeHighPrecisionDefect<Scalar>(matrix, -rhs, x);
        const Vector sums = matrix.cwiseAbs() * Vector::Ones(matrix.cols());
        const Scalar scale = sums.maxCoeff()*xNorm + rhs.template lpNorm<Eigen::Infinity>();
        const Scalar residual = defect.values.template lpNorm<Eigen::Infinity>();
        require(std::isfinite(scale) && residual <= Scalar(1e-10)*scale, "Original system residual exceeds tolerance");
        const auto decimal = [](Scalar value) {
            require(std::isfinite(value), "Nonfinite replay diagnostic");
            std::ostringstream out;
            out.imbue(std::locale::classic());
            out << std::setprecision(std::numeric_limits<Scalar>::max_digits10) << value;
            return out.str();
        };
        Eigen::Index worstRow;
        defect.componentwiseBackwardErrors.maxCoeff(&worstRow);
        return {{"source_backend", source}, {"coordinate_scope", "solver_input_only"},
                {"rows", matrix.rows()}, {"nnz", matrix.nonZeros()},
                {"backend_mantissa_bits", workingBits}, {"worst_row_1based", worstRow + 1},
                {"mantissa_bits", std::numeric_limits<Scalar>::digits},
                {"absolute_residual_inf", decimal(residual)},
                {"normwise_backward_error", decimal(scale ? residual/scale : 0)},
                {"componentwise_backward_error", decimal(defect.backwardMax)},
                {"direction_difference_inf", decimal((x-reference).template lpNorm<Eigen::Infinity>())},
                {"reference_inf", decimal(reference.template lpNorm<Eigen::Infinity>())},
                {"repeated_rhs_error_inf", decimal(repeat)}};
    }
};

Json replaySample(const std::filesystem::path& dir, const std::string& backend) {
    if (backend == "extended_sparselu") {
        Sample<long double> data(dir);
        ExtendedSparseLu solver(data.matrix);
        return data.replay([&](const ExtendedVector& rhs) { return solver.solve(rhs); },
                           std::numeric_limits<long double>::digits);
    }
    const auto* target = vela::detail::findLinearBackend(backend);
    require(target && !target->keepPsi, "Unknown backend or missing block layout");
    Sample<double> data(dir);
    LinearSolver solver(backend);
    solver.setConstraintElimination(false);
    const int bits = target->promoted() ? std::numeric_limits<long double>::digits
                                        : std::numeric_limits<double>::digits;
    return data.replay([&](const VectorXd& rhs) { return solver.solve(data.matrix, rhs); }, bits);
}

} // namespace
