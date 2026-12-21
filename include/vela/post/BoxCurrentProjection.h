#pragma once

#include <array>

namespace vela::detail {

// Output only. Fit all supported directional SG currents in the full plane.
// Pair weights are the squared two-row minors of the weighted direction
// matrix (up to a common factor). This avoids inverting a normal matrix.
template<class Scalar>
std::array<Scalar, 2> projectBoxCurrent(
    const std::array<std::array<Scalar, 2>, 3>& coordinates,
    const std::array<Scalar, 3>& edgeCouple, Scalar area,
    const std::array<Scalar, 4>& gradient,
    const std::array<Scalar, 3>& edge)
{
    std::array<Scalar, 3> length2{}, coupling{}, weight{};
    for (std::size_t k = 0; k < 3; ++k) {
        const auto& a = coordinates[k];
        const auto& b = coordinates[(k + 1) % 3];
        const auto dx = b[0] - a[0], dy = b[1] - a[1];
        length2[k] = dx * dx + dy * dy;
        // A face with less than 1e-12 of the cell area per endpoint
        // carries no reliable directional information for this fit.
        if (edgeCouple[k] * length2[k] > 4e-12L * area)
            coupling[k] = edgeCouple[k];
    }
    Scalar total = 0;
    for (std::size_t k = 0; k < 3; ++k) {
        const auto pair = coupling[k] * coupling[(k + 2) % 3];
        weight[k] = length2[(k + 1) % 3] * pair * pair;
        total += weight[k];
    }
    std::array<Scalar, 2> result{};
    for (std::size_t k = 0; k < 3; ++k) {
        if (weight[k] > 0) {
            std::array<Scalar, 3> drop{};
            drop[(k + 1) % 3] = edge[k];
            drop[(k + 2) % 3] = -edge[(k + 2) % 3];
            for (int axis = 0; axis < 2; ++axis)
                result[axis] += (weight[k] / total) * ((drop[1] - drop[0]) * gradient[axis] +
                                                      (drop[2] - drop[0]) * gradient[axis + 2]);
        } else if (total == 0 && coupling[k] > 0) {
            // One direction only. Use the minimum norm vector along it.
            for (int axis = 0; axis < 2; ++axis)
                result[axis] = edge[k] *
                    (coordinates[(k + 1) % 3][axis] - coordinates[k][axis]) / length2[k];
        }
    }
    return result;
}

} // namespace vela::detail
