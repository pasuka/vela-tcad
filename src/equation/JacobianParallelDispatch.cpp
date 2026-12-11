#include "JacobianParallelDispatch.h"

#include <algorithm>
#include <execution>
#include <numeric>
#include <optional>
#include <vector>
#include <tbb/task_arena.h>

#ifndef _PSTL_PAR_BACKEND_TBB
#error "The Jacobian PSTL experiment requires the libstdc++ TBB backend."
#endif

namespace vela::experimental {

void dispatchJacobianOpenMP(int workers, const std::function<void(std::size_t)>& run)
{
#pragma omp parallel for schedule(static) num_threads(workers)
    for (int worker = 0; worker < workers; ++worker)
        run(static_cast<std::size_t>(worker));
}

void dispatchJacobianTBB(int workers, const std::function<void(std::size_t)>& run)
{
    // Retain the arena across Newton assemblies and limit concurrency locally.
    thread_local std::optional<tbb::task_arena> arena;
    thread_local int arenaWorkers = 0;
    if (arenaWorkers != workers) {
        arena.emplace(workers);
        arenaWorkers = workers;
    }
    std::vector<std::size_t> blocks(static_cast<std::size_t>(workers));
    std::iota(blocks.begin(), blocks.end(), std::size_t{0});
    arena->execute([&] {
        std::for_each(std::execution::par, blocks.begin(), blocks.end(), run);
    });
}

} // namespace vela::experimental
