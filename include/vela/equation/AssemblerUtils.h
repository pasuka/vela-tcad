#pragma once

// Compatibility entry point for existing assemblers and analysis tools.
// New code should include the module that owns the requested operation.
#include "vela/equation/ChargeAssembly.h"
#include "vela/equation/EdgeAvalanche.h"
#include "vela/equation/NodeBandData.h"
#include "vela/equation/BandToBandSource.h"
#include "vela/equation/DDAssembler.h"
#include "vela/physics/BandgapNarrowing.h"
#include "vela/physics/BandToBandTunnelingModel.h"
#include "vela/numerics/FiniteDifference.h"
