#pragma once

#include <cstddef>
#include <string_view>

namespace vela::detail {

// Count physical cores within the caller's effective CPU affinity.
// A serial budget is used if physical topology cannot be determined.
std::size_t availableAssemblyPhysicalCores();

std::size_t selectAssemblyThreads(std::string_view setting, std::size_t availablePhysicalCores);

} // namespace vela::detail
