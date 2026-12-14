#pragma once

#include <cmath>
#include <stdexcept>

namespace vela {

/// Coefficients of the isotropic model with constant reference field.
/// The parameter card uses V/cm for the field and cm^-1 for ionization.
template<class Scalar>
struct OkutoCrowellParameters {
    Scalar a_cm_inv_per_field_power;
    Scalar b_V_per_cm;
    Scalar c_per_K;
    Scalar d_per_K;
    Scalar gamma;
    Scalar delta;
};

template<class Scalar>
struct OkutoCrowellCoefficient {
    Scalar inverse_m;
    Scalar derivative_per_V;
};

template<class Scalar>
OkutoCrowellCoefficient<Scalar> evaluateOkutoCrowell(
    Scalar field_V_per_m, Scalar temperature_K, const OkutoCrowellParameters<Scalar>& parameters)
{
    const auto temperatureOffset = temperature_K - Scalar{300};
    const auto prefactor = Scalar{1} + parameters.c_per_K * temperatureOffset;
    const auto threshold = parameters.b_V_per_cm * (Scalar{1} + parameters.d_per_K * temperatureOffset);
    if (!std::isfinite(field_V_per_m) || field_V_per_m < 0 ||
        !std::isfinite(temperature_K) || temperature_K <= 0 ||
        !std::isfinite(parameters.a_cm_inv_per_field_power) || parameters.a_cm_inv_per_field_power < 0 ||
        !std::isfinite(parameters.b_V_per_cm) || parameters.b_V_per_cm <= 0 ||
        !std::isfinite(prefactor) || prefactor <= 0 || !std::isfinite(threshold) || threshold <= 0 ||
        !std::isfinite(parameters.gamma) || parameters.gamma < 0 ||
        !std::isfinite(parameters.delta) || parameters.delta <= 0)
        throw std::invalid_argument("Invalid Okuto-Crowell coefficients, field or temperature");
    if (field_V_per_m == 0 || parameters.a_cm_inv_per_field_power == 0)
        return {};

    const auto logFieldCm = std::log(field_V_per_m) - std::log(Scalar{100});
    const auto exponent = std::exp(parameters.delta * (std::log(threshold) - logFieldCm));
    if (!std::isfinite(exponent))
        return {};
    const auto logAlpha = std::log(Scalar{100}) + std::log(parameters.a_cm_inv_per_field_power) +
        std::log(prefactor) + parameters.gamma * logFieldCm - exponent;
    const auto alpha = std::exp(logAlpha);
    const auto logSlopeFactor = parameters.gamma + parameters.delta * exponent;
    const auto slope = logSlopeFactor > 0 ?
        std::exp(logAlpha + std::log(logSlopeFactor) - std::log(field_V_per_m)) : Scalar{0};
    if (!std::isfinite(alpha) || !std::isfinite(slope))
        throw std::overflow_error("Nonfinite Okuto-Crowell coefficient");
    return {alpha, slope};
}

} // namespace vela
