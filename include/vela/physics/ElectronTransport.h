#pragma once

#include "vela/physics/CarrierStatistics.h"
#include "vela/physics/DensityGradientQuantumPotential.h"
#include <algorithm>
#include <cmath>

namespace vela {

/// Frozen quantum correction for electron transport. The statistics law and
/// its eta derivative see the same shifted band edge and population factor.
class ElectronTransport {
public:
    ElectronTransport(CarrierStatisticsModel statistics,
                      const DensityGradientQuantumPotentialConfig& quantum)
        : statistics_(statistics),
          exponential_(quantum.enabled && usesFermiDirac(statistics) &&
                       quantum.transportCoupling == "sentaurus_exponential"),
          weight_(exponential_ ? quantum.transportCouplingWeight : 0.0)
    {}

    Real exponentialWeight() const { return weight_; }

    Real potential(Real psi, Real quantum) const
    {
        return psi - (1.0 - weight_) * quantum;
    }

    Real density(Real ni, Real nc, Real psi, Real quantum, Real phin, Real vt) const
    {
        return applyQuantum(vela::electronDensity(
            ni, nc, potential(psi, quantum), phin, vt, statistics_), quantum, vt);
    }

    Real derivativeEta(Real ni, Real nc, Real psi, Real quantum, Real phin, Real vt) const
    {
        return applyQuantum(electronDensityDerivativeEta(
            ni, nc, potential(psi, quantum), phin, vt, statistics_), quantum, vt);
    }

private:
    Real applyQuantum(Real value, Real quantum, Real vt) const
    {
        if (!exponential_)
            return value;
        return value * std::exp(std::clamp(-weight_ * quantum / vt, -500.0, 500.0));
    }

    CarrierStatisticsModel statistics_;
    bool exponential_;
    Real weight_;
};

} // namespace vela
