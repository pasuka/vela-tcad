#include "vela/physics/DensityGradientQuantumPotential.h"
#include "DensityGradientNumerics.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/solver/LinearSolver.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace vela {

using dg_detail::safeExponential;

Real densityGradientStepFunction(Real x)
{
    if (!std::isfinite(x))
        throw std::invalid_argument("density-gradient step argument must be finite.");
    const Real ax = std::abs(x);
    if (ax < 1.0e-4) {
        // 1/2 + x/6 + x^2/24 + x^3/120 + x^4/720
        return 0.5 + x * (1.0 / 6.0 + x * (1.0 / 24.0 +
            x * (1.0 / 120.0 + x / 720.0)));
    }
    if (x > 700.0)
        return std::numeric_limits<Real>::max();
    return (std::expm1(x) - x) / (x * x);
}

Real densityGradientStepFunctionDerivative(Real x)
{
    if (!std::isfinite(x))
        throw std::invalid_argument("density-gradient step argument must be finite.");
    const Real ax = std::abs(x);
    if (ax < 1.0e-4) {
        // 1/6 + x/12 + x^2/40 + x^3/180 + x^4/1008
        return 1.0 / 6.0 + x * (1.0 / 12.0 + x * (1.0 / 40.0 +
            x * (1.0 / 180.0 + x / 1008.0)));
    }
    if (x > 700.0)
        return std::numeric_limits<Real>::max();
    return (std::exp(x) * (x - 2.0) + x + 2.0) / (x * x * x);
}

Real densityGradientCoefficientVm2(
    const DensityGradientQuantumPotentialConfig& config)
{
    return densityGradientCoefficientVm2(
        config.gamma, config.effectiveMassRatio);
}

Real densityGradientCoefficientVm2(Real gamma, Real effectiveMassRatio)
{
    if (!(gamma > 0.0) || !std::isfinite(gamma) ||
        !(effectiveMassRatio > 0.0) ||
        !std::isfinite(effectiveMassRatio)) {
        throw std::invalid_argument(
            "density-gradient gamma and effective mass must be finite and positive.");
    }
    const Real hbar = constants::h / (2.0 * std::acos(-1.0));
    return gamma * hbar * hbar /
        (6.0 * effectiveMassRatio * constants::m0 * constants::q);
}

Real densityGradientOxidePenetrationDepthM(
    Real barrierEffectiveMassRatio,
    Real barrierHeight_V)
{
    if (!(barrierEffectiveMassRatio > 0.0) ||
        !std::isfinite(barrierEffectiveMassRatio) ||
        !(barrierHeight_V > 0.0) || !std::isfinite(barrierHeight_V)) {
        throw std::invalid_argument(
            "density-gradient oxide WKB mass and barrier must be positive.");
    }
    const Real hbar = constants::h / (2.0 * std::acos(-1.0));
    return hbar / std::sqrt(
        2.0 * barrierEffectiveMassRatio * constants::m0 *
        constants::q * barrierHeight_V);
}

DensityGradientQuantumPotentialResult solveElectronDensityGradientPotential(
    const DeviceMesh& mesh,
    const VectorXd& classicalDensity,
    const std::vector<bool>& activeNodes,
    const std::unordered_map<Index, Real>& dirichletPotential_V,
    Real thermalVoltage_V,
    PhysicalUnitSystem units,
    DensityGradientQuantumPotentialConfig config,
    const VectorXd& initialPotential_V)
{
    const VectorXd coefficient = VectorXd::Constant(
        static_cast<int>(mesh.numNodes()), densityGradientCoefficientVm2(config));
    return solveElectronDensityGradientPotential(
        mesh, classicalDensity, coefficient, activeNodes, dirichletPotential_V, {},
        thermalVoltage_V, units, std::move(config), initialPotential_V);
}

DensityGradientQuantumPotentialResult solveElectronDensityGradientPotential(
    const DeviceMesh& mesh,
    const VectorXd& classicalDensity,
    const VectorXd& coefficientVm2,
    const std::vector<bool>& activeNodes,
    const std::unordered_map<Index, Real>& dirichletPotential_V,
    Real thermalVoltage_V,
    PhysicalUnitSystem units,
    DensityGradientQuantumPotentialConfig config,
    const VectorXd& initialPotential_V)
{
    return solveElectronDensityGradientPotential(
        mesh, classicalDensity, coefficientVm2, activeNodes,
        dirichletPotential_V, {}, thermalVoltage_V, units,
        std::move(config), initialPotential_V);
}

DensityGradientQuantumPotentialResult solveElectronDensityGradientPotential(
    const DeviceMesh& mesh,
    const VectorXd& classicalDensity,
    const VectorXd& coefficientVm2,
    const std::vector<bool>& activeNodes,
    const std::unordered_map<Index, Real>& dirichletPotential_V,
    const std::vector<DensityGradientStepBoundary>& stepBoundaries,
    Real thermalVoltage_V,
    PhysicalUnitSystem units,
    DensityGradientQuantumPotentialConfig config,
    const VectorXd& initialPotential_V)
{
    const int nodeCount = static_cast<int>(mesh.numNodes());
    if (classicalDensity.size() != nodeCount ||
        coefficientVm2.size() != nodeCount ||
        activeNodes.size() != static_cast<std::size_t>(nodeCount)) {
        throw std::invalid_argument(
            "density-gradient input sizes must match the mesh node count.");
    }
    if (!(thermalVoltage_V > 0.0) || !std::isfinite(thermalVoltage_V))
        throw std::invalid_argument("density-gradient thermal voltage must be positive.");
    if (config.maxIterations <= 0 || !(config.relativeTolerance >= 0.0) ||
        !(config.absoluteTolerance_V >= 0.0) || !(config.damping > 0.0) ||
        config.damping > 1.0 || !std::isfinite(config.damping) ||
        !(config.maxUpdate_V >= 0.0) || !std::isfinite(config.maxUpdate_V)) {
        throw std::invalid_argument("invalid density-gradient iteration configuration.");
    }

    VectorXd potential = initialPotential_V.size() == nodeCount
        ? initialPotential_V : VectorXd::Zero(nodeCount);
    for (int i = 0; i < nodeCount; ++i) {
        if (!std::isfinite(classicalDensity(i)) || classicalDensity(i) < 0.0)
            throw std::invalid_argument("density-gradient density must be finite and non-negative.");
        if (activeNodes[static_cast<std::size_t>(i)] &&
            (!(coefficientVm2(i) > 0.0) || !std::isfinite(coefficientVm2(i)))) {
            throw std::invalid_argument(
                "density-gradient material coefficient must be finite and positive.");
        }
        if (!std::isfinite(potential(i)))
            potential(i) = 0.0;
        if (!activeNodes[static_cast<std::size_t>(i)])
            potential(i) = 0.0;
    }
    for (const auto& [node, value] : dirichletPotential_V) {
        if (node >= mesh.numNodes() || !std::isfinite(value))
            throw std::invalid_argument("invalid density-gradient Dirichlet boundary.");
        potential(static_cast<int>(node)) = value;
    }
    for (const auto& boundary : stepBoundaries) {
        if (boundary.edgeId >= mesh.numEdges() ||
            !std::isfinite(boundary.barrierHeightN0_V) ||
            !std::isfinite(boundary.barrierHeightN1_V) ||
            !(boundary.barrierEffectiveMassRatio > 0.0) ||
            !std::isfinite(boundary.barrierEffectiveMassRatio) ||
            !(boundary.solvedGamma > 0.0) ||
            !std::isfinite(boundary.solvedGamma) ||
            !(boundary.theta > 0.0) || !std::isfinite(boundary.theta) ||
            !(boundary.alphaDeterminantCubeRoot > 0.0) ||
            !std::isfinite(boundary.alphaDeterminantCubeRoot) ||
            !std::isfinite(boundary.normalDrivingPotentialGradient_V_per_m)) {
            throw std::invalid_argument("invalid density-gradient step boundary.");
        }
        const Edge& edge = mesh.getEdge(boundary.edgeId);
        if (!activeNodes[edge.n0] || !activeNodes[edge.n1])
            throw std::invalid_argument(
                "density-gradient step boundary endpoints must be active.");
    }

    const Real lengthScale_m = units.lengthMPerInternal();
    const Real areaScale_m2 = lengthScale_m * lengthScale_m;
    const Real referenceDensity = std::max<Real>(classicalDensity.maxCoeff(), 1.0);
    const Real densityFloor = std::numeric_limits<Real>::min();
    LinearSolver solver;
    DensityGradientQuantumPotentialResult result;

    for (int iteration = 1; iteration <= config.maxIterations; ++iteration) {
        VectorXd rootDensity(nodeCount);
        VectorXd derivative(nodeCount);
        for (int i = 0; i < nodeCount; ++i) {
            if (!activeNodes[static_cast<std::size_t>(i)]) {
                rootDensity(i) = 0.0;
                derivative(i) = 0.0;
                continue;
            }
            const Real normalized = std::max(classicalDensity(i), densityFloor) /
                referenceDensity;
            rootDensity(i) = std::sqrt(normalized) *
                safeExponential(-potential(i) / (2.0 * thermalVoltage_V));
            derivative(i) = -rootDensity(i) / (2.0 * thermalVoltage_V);
        }

        VectorXd residual = VectorXd::Zero(nodeCount);
        std::vector<Eigen::Triplet<Real>> triplets;
        triplets.reserve(static_cast<std::size_t>(nodeCount) * 8);
        for (Index edgeId = 0; edgeId < mesh.numEdges(); ++edgeId) {
            const Edge& edge = mesh.getEdge(edgeId);
            const int i = static_cast<int>(edge.n0);
            const int j = static_cast<int>(edge.n1);
            if (!activeNodes[edge.n0] || !activeNodes[edge.n1] ||
                edge.length <= 1.0e-30 || edge.couple <= 0.0)
                continue;
            const Real geometryWeight = edge.couple / edge.length;
            const Real laplaceWeightI = coefficientVm2(i) * geometryWeight;
            const Real laplaceWeightJ = coefficientVm2(j) * geometryWeight;
            residual(i) += laplaceWeightI * (rootDensity(j) - rootDensity(i));
            residual(j) += laplaceWeightJ * (rootDensity(i) - rootDensity(j));
            triplets.emplace_back(i, i, -laplaceWeightI * derivative(i));
            triplets.emplace_back(i, j,  laplaceWeightI * derivative(j));
            triplets.emplace_back(j, i,  laplaceWeightJ * derivative(i));
            triplets.emplace_back(j, j, -laplaceWeightJ * derivative(j));
        }

        // Sentaurus Eq. 233: analytic 1-D step condition on an interface
        // between a solved semiconductor and an unsolved nonmetal region.
        // In the transformed u equation, C*dn(u) =
        // C*u*(dn(drive)-dn(Lambda))/(2*Vt).  Linear edge shape functions
        // give each endpoint half of the physical interface-segment length.
        const Real hbar = constants::h / (2.0 * std::acos(-1.0));
        const Real kT_J = thermalVoltage_V * constants::q;
        for (const auto& boundary : stepBoundaries) {
            const Edge& edge = mesh.getEdge(boundary.edgeId);
            const Real endpointLength_m = 0.5 * edge.length * lengthScale_m;
            const Real kappa = std::sqrt(
                24.0 * boundary.barrierEffectiveMassRatio * constants::m0 * kT_J /
                (hbar * hbar * boundary.solvedGamma *
                 boundary.alphaDeterminantCubeRoot));
            const int rows[2] = {
                static_cast<int>(edge.n0), static_cast<int>(edge.n1)};
            const Real barriers[2] = {
                boundary.barrierHeightN0_V, boundary.barrierHeightN1_V};
            for (int endpoint = 0; endpoint < 2; ++endpoint) {
                const int row = rows[endpoint];
                const Real lambda = potential(row);
                const Real barrier = barriers[endpoint];
                const Real argument =
                    2.0 * boundary.theta * (lambda - barrier) / thermalVoltage_V;
                const Real step = densityGradientStepFunction(argument);
                const Real stepDerivative =
                    densityGradientStepFunctionDerivative(argument);
                const Real normalLambdaGradient =
                    kappa * (barrier - lambda) * step;
                const Real normalLambdaGradientDerivative = -kappa * (
                    step + (lambda - barrier) *
                        (2.0 * boundary.theta / thermalVoltage_V) *
                        stepDerivative);
                const Real scale = coefficientVm2(row) * endpointLength_m /
                    (2.0 * thermalVoltage_V);
                const Real transformedNormalGradient =
                    boundary.normalDrivingPotentialGradient_V_per_m -
                    normalLambdaGradient;
                residual(row) += scale * rootDensity(row) * transformedNormalGradient;
                triplets.emplace_back(
                    row, row,
                    scale * (derivative(row) * transformedNormalGradient -
                        rootDensity(row) * normalLambdaGradientDerivative));
            }
        }

        for (int i = 0; i < nodeCount; ++i) {
            if (!activeNodes[static_cast<std::size_t>(i)]) {
                residual(i) = potential(i);
                triplets.emplace_back(i, i, 1.0);
                continue;
            }
            const Real volume_m2 = mesh.getNode(static_cast<Index>(i)).volume * areaScale_m2;
            residual(i) += potential(i) * rootDensity(i) * volume_m2;
            triplets.emplace_back(
                i, i, (rootDensity(i) + potential(i) * derivative(i)) * volume_m2);
        }

        for (const auto& [node, value] : dirichletPotential_V) {
            const int row = static_cast<int>(node);
            residual(row) = potential(row) - value;
            triplets.emplace_back(row, row, 1.0);
        }

        SparseMatrixd jacobian(nodeCount, nodeCount);
        jacobian.setFromTriplets(triplets.begin(), triplets.end());
        // Replace constrained rows after summation, including edge entries.
        for (const auto& [node, value] : dirichletPotential_V) {
            (void)value;
            const int row = static_cast<int>(node);
            for (int outer = 0; outer < jacobian.outerSize(); ++outer) {
                for (SparseMatrixd::InnerIterator entry(jacobian, outer); entry; ++entry) {
                    if (entry.row() == row)
                        entry.valueRef() = entry.col() == row ? 1.0 : 0.0;
                }
            }
        }
        for (int row = 0; row < nodeCount; ++row) {
            if (activeNodes[static_cast<std::size_t>(row)])
                continue;
            for (int outer = 0; outer < jacobian.outerSize(); ++outer) {
                for (SparseMatrixd::InnerIterator entry(jacobian, outer); entry; ++entry) {
                    if (entry.row() == row)
                        entry.valueRef() = entry.col() == row ? 1.0 : 0.0;
                }
            }
        }
        jacobian.prune(0.0);

        result.residualInfinityNorm = residual.lpNorm<Eigen::Infinity>();
        VectorXd update = solver.solve(jacobian, -residual);
        Real updateNorm = update.lpNorm<Eigen::Infinity>();
        Eigen::Index maxUpdateIndex = 0;
        update.cwiseAbs().maxCoeff(&maxUpdateIndex);
        if (config.maxUpdate_V > 0.0 && updateNorm > config.maxUpdate_V) {
            update *= config.maxUpdate_V / updateNorm;
            updateNorm = config.maxUpdate_V;
        }
        potential += config.damping * update;
        for (const auto& [node, value] : dirichletPotential_V)
            potential(static_cast<int>(node)) = value;
        result.iterations = iteration;
        result.lastUpdateInfinityNorm_V = config.damping * updateNorm;
        result.maxUpdateNode = static_cast<Index>(maxUpdateIndex);
        result.maxUpdateNodeValue_V = config.damping * update(maxUpdateIndex);
        const Real scale = std::max<Real>(potential.lpNorm<Eigen::Infinity>(), 1.0);
        if (updateNorm <= config.absoluteTolerance_V + config.relativeTolerance * scale) {
            result.converged = true;
            break;
        }
    }
    result.potentialInfinityNorm_V = potential.lpNorm<Eigen::Infinity>();
    result.potential_V = std::move(potential);
    return result;
}

} // namespace vela
