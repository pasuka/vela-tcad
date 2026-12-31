#pragma once

#include "vela/simulation/DCSweep.h"
#include <nlohmann/json.hpp>
#ifdef VELA_ENABLE_HDF5_STATE
#include "vela/io/DDSolutionState.h"
#endif

namespace vela::sweep_detail {

struct ArchiveCache {
    std::string stateMeshSha256;
    std::string stateSourceKey;
    nlohmann::json stateSources;
};

void includeInputFiles(nlohmann::json& value, const std::filesystem::path& cfgDir);

class SweepArchiveScope {
public:
    SweepArchiveScope(const nlohmann::json& cfg, const std::filesystem::path& cfgDir,
                      const DeviceMesh& mesh, const UnitScalingConfig& scaling,
                      ArchiveCache* cache);

private:
#ifdef VELA_ENABLE_HDF5_STATE
    std::unique_ptr<DDStateArchiveScope> archiveScope;
#endif
};

struct SweepStateFiles {
    Index nodeCount;
    const DCSweepConfig& sweep;
    const std::unordered_map<std::string, Real>& baseBiases;

    DDSolution load(const std::filesystem::path& path) const;
    void save(const std::filesystem::path& path, const DDSolution& solution,
              Real bias, const char* role,
              const std::string& terminalRowHash = {}) const;
    void saveSecant(const nlohmann::json& cfg, const DDSolution& current,
                    Real previousBias, const DDSolution& previous) const;
    std::pair<Real, DDSolution> loadSecant(const nlohmann::json& cfg, const DDSolution& current) const;
    void saveAccepted(const std::string& prefixString, Real voltage,
                      const DDSolution& solution) const;
};

} // namespace vela::sweep_detail
