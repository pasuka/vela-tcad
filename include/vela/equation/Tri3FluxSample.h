#pragma once

#include "vela/core/Types.h"

namespace vela {
// Oriented contribution to the continuity rows, before contact constraints.
// Add flux to node0 and subtract it from node1. Interior mesh edges usually
// have two cell contributions. Values use the carrier-term probe row scale.
struct Tri3FluxSample {
    Index cell, node0, node1;
    bool electron;
    double flux;
};
} // namespace vela
