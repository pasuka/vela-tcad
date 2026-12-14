#pragma once

#include "vela/solver/ExtendedSparseLu.h"
#include <array>
#include <span>
#include <vector>

namespace vela {

struct ExtendedMetalResistivity {
    long double reference_ohm_cm;
    long double linear_per_K;
    long double quadratic_per_K2;

    long double atTemperature(long double temperature_K) const;
};

struct ExtendedMetalTriangle {
    std::array<Index, 3> nodes;
    long double resistivity_ohm_cm;
};

/// P1 sheet conductivity on metal-local vertices. Drop is relative to the
/// component's pad and expressed in V. Current rows use A per micrometer of
/// out-of-plane depth. Keep the unconstrained pad rows for reaction currents.
class ExtendedMetalConductivity {
public:
    ExtendedMetalConductivity(std::span<const std::array<long double, 2>> coordinates_um,
                              std::span<const ExtendedMetalTriangle> triangles);

    const ExtendedSparseMatrix& jacobian() const { return jacobian_; }
    ExtendedVector residual(const ExtendedVector& drop_V, const ExtendedVector& injection_A_per_um) const;

private:
    struct Link {
        Index from;
        Index to;
        long double conductance_S_per_um;
    };

    std::vector<Link> links_;
    ExtendedSparseMatrix jacobian_;
};

} // namespace vela
