#include "vela/equation/ExtendedMetalDevice.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vela {

ExtendedSeriesResistorFrame assembleExtendedMetalDevice(
    const ExtendedPopulationState& state, ExtendedPopulationDeviceSystem device,
    const ExtendedMetalConductivity& conductivity,
    std::span<const ExtendedMetalPotentialBinding> potentialBindings,
    std::span<const Index> pads, std::span<const Index> drivenPads,
    const ExtendedVector& injection_A_per_um, const ExtendedSparseMatrix& injectionDerivative,
    std::span<const Index> drivenComponentNodes)
{
    const auto classical = state.coordinates.size();
    const auto quantum = state.quantumPotential_V.size();
    const auto population = classical + quantum;
    const auto metal = state.metalFermiDrop_V.size();
    const auto total = population + metal;
    const auto nodes = static_cast<Index>(classical / 3);
    if (classical <= 0 || classical % 3 || (quantum && quantum != 2 * nodes) || metal <= 0 || pads.empty() ||
        device.jacobian.rows() != population || device.jacobian.cols() != population ||
        device.residual.size() != population || device.voltageDerivative.size() != population ||
        injectionDerivative.rows() != metal || injectionDerivative.cols() != population ||
        !std::isfinite(state.potentialScale_V) || state.potentialScale_V <= 0)
        throw std::invalid_argument("Invalid coupled metal system dimensions or scale");

    std::vector<bool> isPad(metal, false), driven(metal, false), bound(nodes, false);
    for (const auto i : pads) {
        if (i >= isPad.size() || isPad[i])
            throw std::invalid_argument("Invalid or repeated finite metal pad vertex");
        isPad[i] = true;
    }
    for (const auto i : drivenPads) {
        if (i >= driven.size() || !isPad[i] || driven[i])
            throw std::invalid_argument("Invalid driven finite metal pad vertex");
        driven[i] = true;
    }
    std::vector<bool> inDrivenComponent(metal, false);
    std::optional<ExtendedConservativePort> conservative;
    if (!drivenComponentNodes.empty()) {
        conservative.emplace(ExtendedVector::Zero(total), 0.L);
        for (const auto i : drivenComponentNodes) {
            if (i >= inDrivenComponent.size() || inDrivenComponent[i] || (isPad[i] && !driven[i]))
                throw std::invalid_argument("Invalid driven finite metal component vertex");
            inDrivenComponent[i] = true;
        }
        for (const auto i : drivenPads)
            if (!inDrivenComponent[i])
                throw std::invalid_argument("Driven metal pad missing from its component");
    }

    std::vector<Eigen::Triplet<long double>> entries;
    entries.reserve(device.jacobian.nonZeros() + conductivity.jacobian().nonZeros() +
                    injectionDerivative.nonZeros() + potentialBindings.size() + pads.size());
    const auto metalResidual = conductivity.residual(state.metalFermiDrop_V, injection_A_per_um);
    if (conservative)
        for (const auto i : drivenComponentNodes)
            conservative->current_A_per_um -= injection_A_per_um[i];
    for (Eigen::Index i = 0; i < metal; ++i)
        device.coupledRestorationRows.push_back(static_cast<int>(population + i));
    device.residual.conservativeResize(total);
    device.residual.tail(metal) = metalResidual;
    device.voltageDerivative.conservativeResize(total);
    device.voltageDerivative.tail(metal).setZero();
    ExtendedVector currentDerivative = ExtendedVector::Zero(total);
    long double current = 0;
    for (const auto i : pads) {
        if (driven[i])
            current += metalResidual[i];
        device.residual[population + i] = state.metalFermiDrop_V[i];
        entries.emplace_back(population + i, population + i, 1.L);
        device.prescribedAlgebraicRows.push_back(static_cast<int>(population + i));
    }

    for (const auto [i, j] : potentialBindings) {
        if (i >= bound.size() || j >= isPad.size() || bound[i] ||
            device.jacobian.coeff(i, i) != 1.L ||
            (device.voltageDerivative[i] != 0.L && device.voltageDerivative[i] != -1.L / state.potentialScale_V))
            throw std::invalid_argument("Invalid finite metal device potential constraint");
        bound[i] = true;
        device.prescribedAlgebraicRows.push_back(static_cast<int>(i));
        device.coupledRestorationRows.push_back(static_cast<int>(i));
        device.residual[i] -= state.metalFermiDrop_V[j] / state.potentialScale_V;
        entries.emplace_back(i, population + j, -1.L / state.potentialScale_V);
    }
    std::erase_if(device.retainedIndependentPotentialRows, [&](int row) { return bound.at(row); });

    for (Eigen::Index col = 0; col < population; ++col) {
        for (ExtendedSparseMatrix::InnerIterator term(device.jacobian, col); term; ++term) {
            if (term.row() < static_cast<Eigen::Index>(nodes) && bound[term.row()] && term.row() != col)
                throw std::invalid_argument("Finite metal interface requires a prescribed silicon potential");
            entries.emplace_back(term.row(), col, term.value());
        }
        for (ExtendedSparseMatrix::InnerIterator term(injectionDerivative, col); term; ++term) {
            if (inDrivenComponent[term.row()])
                conservative->derivative[col] -= term.value();
            if (driven[term.row()])
                currentDerivative[col] -= term.value();
            if (!isPad[term.row()])
                entries.emplace_back(population + term.row(), col, -term.value());
        }
    }
    for (Eigen::Index col = 0; col < metal; ++col) {
        for (ExtendedSparseMatrix::InnerIterator term(conductivity.jacobian(), col); term; ++term) {
            if (driven[term.row()])
                currentDerivative[population + col] += term.value();
            if (!isPad[term.row()])
                entries.emplace_back(population + term.row(), population + col, term.value());
        }
    }
    device.jacobian.resize(total, total);
    device.jacobian.setFromTriplets(entries.begin(), entries.end());
    return {std::move(device), std::move(currentDerivative), current, std::move(conservative)};
}

} // namespace vela
