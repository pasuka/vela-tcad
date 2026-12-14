#pragma once

#include "vela/equation/ExtendedMetalConductivity.h"
#include "vela/solver/ExtendedFixedBiasNewton.h"

namespace vela {

struct ExtendedMetalPotentialBinding {
    Index deviceNode;
    Index metalNode;
};

/// Append metal KCL and its derivatives to a population system whose
/// interface potential rows contain the zero-drop boundary conditions.
/// The silicon assembly supplies the signed current injected into each
/// metal vertex and its derivatives in the population coordinates.
ExtendedSeriesResistorFrame assembleExtendedMetalDevice(
    const ExtendedPopulationState& state, ExtendedPopulationDeviceSystem device,
    const ExtendedMetalConductivity& conductivity,
    std::span<const ExtendedMetalPotentialBinding> potentialBindings,
    std::span<const Index> pads, std::span<const Index> drivenPads,
    const ExtendedVector& injection_A_per_um, const ExtendedSparseMatrix& injectionDerivative,
    std::span<const Index> drivenComponentNodes = {});

} // namespace vela
