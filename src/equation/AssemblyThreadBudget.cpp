#include "vela/equation/detail/AssemblyThreadBudget.h"

#include <algorithm>
#include <bit>
#include <charconv>
#include <stdexcept>
#include <utility>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <vector>
#elif defined(__linux__)
#include <sched.h>
#include <fstream>
#include <set>
#include <string>
#endif

namespace vela::detail {

std::size_t selectAssemblyThreads(std::string_view setting, std::size_t availablePhysicalCores)
{
    const auto limit = std::bit_floor(std::max<std::size_t>(1, availablePhysicalCores));
    if (setting.empty() || setting == "auto")
        return limit;

    std::size_t count = 0;
    const auto end = setting.data() + setting.size();
    const auto parsed = std::from_chars(setting.data(), end, count);
    if (parsed.ec != std::errc{} || parsed.ptr != end || !std::has_single_bit(count) || count > limit)
        throw std::invalid_argument("VELA_JACOBIAN_ASSEMBLY_THREADS must be auto or a power of two "
                                    "within the available physical-core budget");
    return count;
}

std::size_t availableAssemblyPhysicalCores()
{
#ifdef _WIN32
    DWORD_PTR processMask = 0, systemMask = 0;
    GROUP_AFFINITY affinity{};
    if (!GetProcessAffinityMask(GetCurrentProcess(), &processMask, &systemMask) ||
        !GetThreadGroupAffinity(GetCurrentThread(), &affinity))
        return 1;
    // For the current process, the affinity mask is in the caller's group.
    const auto allowed = processMask & affinity.Mask;
    if (allowed == 0)
        return 1;

    static const auto cores = [] {
        std::vector<GROUP_AFFINITY> items;
        DWORD bytes = 0;
        if (GetLogicalProcessorInformationEx(RelationProcessorCore, nullptr, &bytes) ||
            GetLastError() != ERROR_INSUFFICIENT_BUFFER || bytes == 0)
            return items;
        std::vector<std::max_align_t> storage((bytes + sizeof(std::max_align_t) - 1) /
                                             sizeof(std::max_align_t));
        auto* data = reinterpret_cast<std::byte*>(storage.data());
        if (!GetLogicalProcessorInformationEx(RelationProcessorCore,
                reinterpret_cast<PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX>(data), &bytes))
            return items;
        for (std::size_t offset = 0; offset < bytes;) {
            const auto* record =
                reinterpret_cast<const SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX*>(data + offset);
            if (record->Relationship == RelationProcessorCore && record->Processor.GroupCount == 1)
                items.push_back(record->Processor.GroupMask[0]);
            offset += record->Size;
        }
        return items;
    }();
    return std::max<std::size_t>(1, std::count_if(cores.begin(), cores.end(), [&](const auto& core) {
        return core.Group == affinity.Group && (core.Mask & allowed) != 0;
    }));
#elif defined(__linux__)
    cpu_set_t affinity;
    CPU_ZERO(&affinity);
    if (sched_getaffinity(0, sizeof(affinity), &affinity) != 0)
        return 1;
    thread_local cpu_set_t previous{};
    thread_local std::size_t cached = 1;
    if (!CPU_EQUAL(&previous, &affinity)) {
        std::set<std::string> siblingGroups;
        for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
            if (!CPU_ISSET(cpu, &affinity))
                continue;
            std::ifstream topology("/sys/devices/system/cpu/cpu" + std::to_string(cpu) +
                                   "/topology/thread_siblings_list");
            std::string siblings;
            if (topology >> siblings)
                siblingGroups.insert(std::move(siblings));
        }
        previous = affinity;
        cached = std::max<std::size_t>(1, siblingGroups.size());
    }
    return cached;
#else
    return 1;
#endif
}

} // namespace vela::detail
