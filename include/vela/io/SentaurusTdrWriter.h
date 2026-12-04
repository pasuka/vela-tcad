#pragma once

#include "vela/io/SentaurusTdrReader.h"

namespace vela {

/// Write a two-dimensional, single-state Sentaurus TDR v16.
/// Vertices are in micrometres and field arrays are indexed by material region.
void writeSentaurusHdf5Tdr(const std::string& filename, const SentaurusTdrInventory& snapshot);

#ifdef VELA_ENABLE_OGAWA_TDR
/// Write the same snapshot as a single-state, ODC-1 compressed Ogawa TDR v17.
void writeSentaurusOgawaTdr(const std::string& filename, const SentaurusTdrInventory& snapshot);
#endif

} // namespace vela
