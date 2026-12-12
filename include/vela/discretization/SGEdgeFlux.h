#pragma once

#include "vela/core/CarrierType.h"
#include "vela/discretization/ScharfetterGummel.h"
#include "vela/discretization/SgFluxArithmetic.h"

namespace vela {

/// Values in mesh edge order. Potential and quasi-Fermi pairs must use the
/// same reference. A drift drop may have a different rounding history.
struct SGPair {
    Real left, right;
};

struct SGFermiState {
    SGPair eta;
    SGPair einsteinDensity; // Classical density even for quantum electrons.
    Real drift;
};

/// Stateless 0 -> 1 continuity flux. Geometry, mobility, terminal orientation
/// and charge conversion stay with the caller. No edge or thread-local cache.
struct SGEdgeFlux {
    CarrierType carrier;
    Real vt;
    SGBoltzmannFluxPolicy policy;

    Real boltzmann(SGPair ni, SGPair psi, SGPair qf, Real coefficient) const
    {
        const auto flux = carrier == CarrierType::Electron
            ? sgElectronBoltzmannContinuityFlux : sgHoleBoltzmannContinuityFlux;
        return flux(ni.left, ni.right, psi.left, psi.right, qf.left, qf.right,
                    vt, coefficient, policy);
    }

    Real fermi(SGPair density, const SGFermiState& state, SGPair qf,
               Real coefficient, FermiSgFormulation formulation) const
    {
        if (carrier == CarrierType::Electron)
            return sgElectronFermiDiracQuantumContinuityFlux(
                density.left, density.right, state.einsteinDensity.left, state.einsteinDensity.right,
                state.eta.left, state.eta.right, state.drift,
                qf.left, qf.right, vt, coefficient, formulation);
        return sgHoleFermiDiracContinuityFlux(
            density.left, density.right, state.eta.left, state.eta.right, state.drift,
            qf.left, qf.right, vt, coefficient, formulation);
    }

    Real population(SGPair density, SGPair ni, Real drop, Real coefficient) const
    {
        return sgBoltzmannPopulationContinuityFlux(
            density.left, density.right, ni.left, ni.right,
            carrier == CarrierType::Electron ? drop : -drop,
            vt, coefficient, policy.includeNiGradientDrift);
    }

    Real packedPopulation(SGPair density, SGPair ni, SGPair packedPsi,
                          Real scale, Real coefficient) const
    {
        const auto drift = sgPopulationEdgeDrift(packedPsi.left, packedPsi.right,
            carrier == CarrierType::Electron ? scale : -scale, vt,
            ni.left, ni.right, policy.includeNiGradientDrift);
        return populationFromDrift(density, drift, coefficient);
    }

    Real bandArgument(SGPair psi, const detail::SgBandOffset& left,
                      const detail::SgBandOffset& right) const
    {
        const Real inverseVt = 1.0 / vt;
        return detail::sgSeparateBandArgument(psi.left * inverseVt, psi.right * inverseVt,
                                             left, right, carrier == CarrierType::Electron);
    }

    Real populationFromDrift(SGPair density, numerics::SplitCoordinate drift,
                             Real coefficient) const
    {
        return sgBoltzmannPopulationContinuityFluxFromDrift(
            density.left, density.right, drift, vt, coefficient, 0., 0., 0.);
    }
};

} // namespace vela
