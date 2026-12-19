#pragma once

#include "vela/discretization/ElementQfGradient.h"
#include "vela/equation/TransportMobility.h"

namespace vela::detail {

// Physical potentials and densities are supplied by the caller. A Jacobian
// probe can supply perturbed cell-local values without building global fields.
struct ElementQfTransport {
    ElementQfGradientCellCurrent current;
    Real mun = 0.0, mup = 0.0;
};

inline Real elementMobilityDoping(const DeviceMesh& mesh, Index cellId,
    const DopingModel& doping, const MobilityModelConfig& config)
{
    if (config.dopingConcentrationBasis == "total_impurity" ||
        config.dopingConcentrationBasis == "cell_reconstructed_total_impurity")
        return cellAverageTotalImpurity(mesh, doping, cellId);
    Real sum = 0.0;
    for (Index node : mesh.getCell(cellId).node_ids)
        sum += doping.netDoping(node);
    return sum / 3.0;
}

template<class Potential, class ElectronQf, class HoleQf, class Electrons, class Holes>
ElementQfTransport evaluateElementQf(
    const DeviceMesh& mesh, const Cell& cell, const Material& material,
    const MobilityModel& mobility, const MobilityModelConfig& config,
    Real doping, Real fieldFactor, const Potential& psi,
    const ElectronQf& phin, const HoleQf& phip, const Electrons& n, const Holes& p)
{
    const auto state = reconstructElementQf(mesh, cell, phin, phip, n, p);
    if (state.area <= 0.0)
        return {};
    const bool qf = config.highFieldDrivingForce == "quasi_fermi_gradient";
    bool valid = false;
    Real area = 0.0;
    const Real field = qf ? 0.0 :
        cellScalarGradient(mesh, cell, psi, valid, area).norm() * fieldFactor;
    const Real mun = mobility.electronMobility(material, doping, state.electronDensity,
        state.holeDensity, qf ? state.electronGradient.norm() * fieldFactor : field);
    const Real mup = mobility.holeMobility(material, doping, state.electronDensity,
        state.holeDensity, qf ? state.holeGradient.norm() * fieldFactor : field);
    return {elementQfGradientCellCurrent(mesh, cell, state, mun, mup, fieldFactor), mun, mup};
}

} // namespace vela::detail
