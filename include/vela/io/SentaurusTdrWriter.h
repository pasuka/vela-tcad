#pragma once

#include "vela/io/SentaurusTdrReader.h"

namespace vela {

/// Write a two-dimensional, single-state Sentaurus TDR v16.
/// Vertices are in micrometres and field arrays are indexed by material region.
void writeSentaurusHdf5Tdr(const std::string& filename, const SentaurusTdrInventory& snapshot);

} // namespace vela
