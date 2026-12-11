#pragma once

#include <cstddef>
#include <functional>

namespace vela::experimental {

void dispatchJacobianOpenMP(int workers, const std::function<void(std::size_t)>& run);
void dispatchJacobianTBB(int workers, const std::function<void(std::size_t)>& run);

} // namespace vela::experimental
