#pragma once

#include "vela/core/ArithmeticPrecision.h"
#include <nlohmann/json_fwd.hpp>
#include <stdexcept>

namespace vela {

struct SemiconductorArithmetic {
    ArithmeticReal bandgap_eV;
    ArithmeticReal affinity_eV;
    ArithmeticReal electronsDOS_cm3;
    ArithmeticReal holesDOS_cm3;
    ArithmeticReal intrinsicDensity_cm3;
    ArithmeticReal referencePotential_V;
};

/// Evaluate the active Formula 1 parameters from their original PAR literals.
SemiconductorArithmetic evaluateSemiconductorArithmetic(
    const nlohmann::json& input, ArithmeticReal temperature_K);

/// Temperature contribution relative to the parameter reference for Sentaurus
/// affinity, excluding the dopant-dependent bandgap shift.
inline ArithmeticReal sentaurusAffinityTemperatureShift(
    ArithmeticReal temperature_K, ArithmeticReal reference_K,
    ArithmeticReal alpha, ArithmeticReal beta)
{
    const auto term = [&](ArithmeticReal t) {
        if (t == 0)
            return ArithmeticReal{0};
        if (!(t > 0 && t + beta > 0))
            throw std::invalid_argument("Invalid Sentaurus affinity temperature operands");
        return alpha * t * t / (2 * (t + beta));
    };
    return term(temperature_K) - term(reference_K);
}

} // namespace vela
