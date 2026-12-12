#pragma once

#include "vela/core/ArithmeticPrecision.h"
#include "vela/equation/detail/AssemblyThreadBudget.h"
#include "vela/core/PerformanceProfiler.h"
#include <algorithm>
#include <cstdlib>
#include <exception>
#include <bit>
#include <string_view>
#include <thread>
#include <vector>
#include "vela/physics/MobilityModel.h"

#if defined(VELA_HAS_JACOBIAN_DISPATCH_EXPERIMENT) && !defined(VELA_ARITHMETIC_EXTENDED80)
#include "JacobianParallelDispatch.h"
#endif

namespace vela::assembly {

enum class EdgeDispatcher { JThread, OpenMP, TBB };

template <class ProcessRange>
void runJacobianRanges(Index length, Index workers, const ProcessRange& process,
                       EdgeDispatcher dispatcher = EdgeDispatcher::JThread, bool observeDispatch = false,
                       std::string_view observation = "jacobian.dispatch_threads_observed")
{
    if (workers <= 1 || length <= 1) {
        process(0, 0, length);
        return;
    }
    workers = std::bit_floor(std::min(workers, length));
    std::vector<std::exception_ptr> errors(workers);
    std::vector<std::thread::id> threadIds(observeDispatch ? workers : 0);
    const auto run = [&](Index worker) {
        if (observeDispatch)
            threadIds[worker] = std::this_thread::get_id();
        const Index quotient = length / workers;
        const Index remainder = length % workers;
        const Index first = worker * quotient + std::min(worker, remainder);
        const Index last = first + quotient + (worker < remainder);
        try {
            process(worker, first, last);
        } catch (...) {
            errors[worker] = std::current_exception();
        }
    };
    switch (dispatcher) {
    case EdgeDispatcher::JThread: {
        std::vector<std::jthread> threads;
        threads.reserve(workers - 1);
        for (Index worker = 1; worker < workers; ++worker)
            threads.emplace_back(run, worker);
        run(0);
        for (auto& thread : threads)
            thread.join();
        break;
    }
#if defined(VELA_HAS_JACOBIAN_DISPATCH_EXPERIMENT) && !defined(VELA_ARITHMETIC_EXTENDED80)
    case EdgeDispatcher::OpenMP:
        experimental::dispatchJacobianOpenMP(static_cast<int>(workers), run);
        break;
    case EdgeDispatcher::TBB:
        experimental::dispatchJacobianTBB(static_cast<int>(workers), run);
        break;
#else
    default:
        throw std::logic_error("Jacobian dispatcher is unavailable in this build");
#endif
    }
    if (observeDispatch) {
        std::sort(threadIds.begin(), threadIds.end());
        const auto unique = std::unique(threadIds.begin(), threadIds.end());
        observePerformanceValue(observation,
                                static_cast<double>(unique - threadIds.begin()));
    }
    for (const auto& error : errors)
        if (error)
            std::rethrow_exception(error);
}

inline Index igbtAssemblyWorkers(const MobilityModelConfig& mobility)
{
    if constexpr (compiledArithmeticPrecision != ArithmeticPrecision::Double)
        return 1;
    const char* request = std::getenv("VELA_IGBT_BUFFERED_THREADS");
    if (!request || mobility.model != "phumob_field_lombardi" ||
        mobility.edgeAveraging != "element_box_phumob" ||
        mobility.highFieldDrivingForce != "electric_field_parallel_to_interface")
        return 1;
    return detail::selectAssemblyThreads(request, detail::availableAssemblyPhysicalCores());
}

} // namespace vela::assembly
