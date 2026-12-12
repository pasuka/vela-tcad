#include "DCSweepState.h"
#include "DCSweepDiagnostics.h"
#include "vela/io/DDSolutionCsv.h"
#include "vela/io/StateIdentity.h"
#include <fstream>
#include <stdexcept>

namespace vela::sweep_detail {

void includeInputFiles(nlohmann::json& value, const std::filesystem::path& cfgDir)
{
    if (value.is_array()) {
        for (auto& child : value) includeInputFiles(child, cfgDir);
    } else if (value.is_object()) {
        for (auto& [name, child] : value.items()) {
            if (name.ends_with("_file") && child.is_string()) {
                const auto path = std::filesystem::absolute(
                    cfgDir / child.get<std::string>()).lexically_normal();
                std::ifstream file(path, std::ios::binary);
                if (!file) throw std::runtime_error(
                    "DCSweep: cannot read prepared input: " + path.string());
                const std::string bytes((std::istreambuf_iterator<char>(file)), {});
                child = {{"path", path.string()}, {"bytes", bytes}};
            } else includeInputFiles(child, cfgDir);
        }
    }
}

SweepArchiveScope::SweepArchiveScope(
    const nlohmann::json& cfg, const std::filesystem::path& cfgDir,
    const DeviceMesh& mesh, const UnitScalingConfig& scaling, ArchiveCache* cache)
{
    const auto stateFormat = cfg.value("state_format", std::string("hdf5"));
    if (stateFormat != "hdf5")
        throw std::invalid_argument("DCSweep: unknown state_format");
#ifdef VELA_ENABLE_HDF5_STATE
    if (cache && cache->stateMeshSha256.empty())
        cache->stateMeshSha256 = stateMeshIdentity(mesh, scaling);
    const auto identity = cache ? cache->stateMeshSha256 : stateMeshIdentity(mesh, scaling);
    nlohmann::json inputSources;
    if (cache) {
        // Base input bytes were already checked above. Additional mobility
        // file bytes are also compared, so same-path edits invalidate hashes.
        nlohmann::json extra = nlohmann::json::object();
        for (const char* key : {"mobility", "mobility_SI"})
            if (cfg.contains(key)) extra[key] = cfg.at(key);
        if (cfg.contains("solver") && cfg.at("solver").contains("mobility"))
            extra["solver"]["mobility"] = cfg.at("solver").at("mobility");
        includeInputFiles(extra, cfgDir);
        const auto extraKey = extra.dump();
        if (cache->stateSources.is_null() || cache->stateSourceKey != extraKey) {
            cache->stateSources = stateInputProvenance(cfg, cfgDir);
            cache->stateSourceKey = extraKey;
        }
        inputSources = cache->stateSources;
    } else inputSources = stateInputProvenance(cfg, cfgDir);
    archiveScope = std::make_unique<DDStateArchiveScope>(nlohmann::json{
        {"mode", "dd"}, {"mesh_sha256", identity},
        {"potential_origin_V", cfg.value("potential_origin_V", 0.)},
        {"input_file_sha256", inputSources},
        {"source_config_sha256", stateSha256(cfg.dump())}});
#else
    throw std::invalid_argument("HDF5 state archives not enabled in this build");
#endif
}

DDSolution SweepStateFiles::load(const std::filesystem::path& path) const
{
    return readDDSolutionState(path, nodeCount, sweep.scaling);
}

void SweepStateFiles::save(const std::filesystem::path& path, const DDSolution& solution,
                           Real bias, const char* role) const
{
#ifdef VELA_ENABLE_HDF5_STATE
    auto metadata = *activeDDStateArchiveMetadata();
    metadata["bias_V"] = bias;
    metadata["bias_contact"] = sweep.contact;
    metadata["state_role"] = role;
    metadata["contact_biases_V"] = baseBiases;
    metadata["contact_biases_V"][sweep.contact] = bias;
    DDStateArchiveScope stateScope(std::move(metadata));
#endif
    writeDDSolutionState(path, solution, sweep.scaling);
}

void SweepStateFiles::saveAccepted(const std::string& prefixString, Real voltage,
                                   const DDSolution& solution) const
{
    if (prefixString.empty())
        return;
    const std::filesystem::path prefix(prefixString);
    const std::filesystem::path path =
        prefix.parent_path() /
        (prefix.filename().string() + "_bias_" + biasToken(voltage) + ".h5");
    save(path, solution, voltage, "accepted");
}

} // namespace vela::sweep_detail
