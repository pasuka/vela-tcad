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
                           Real bias, const char* role,
              const std::string& terminalRowHash) const
{
#ifdef VELA_ENABLE_HDF5_STATE
    auto metadata = *activeDDStateArchiveMetadata();
    metadata["bias_V"] = bias;
    metadata["bias_contact"] = sweep.contact;
    metadata["state_role"] = role;
    if (!terminalRowHash.empty())
        metadata["terminal_row_sha256"] = terminalRowHash;
    if (sweep.frozenSupplyVoltage_V)
        metadata["supply_voltage_V"] = *sweep.frozenSupplyVoltage_V;
    metadata["contact_biases_V"] = baseBiases;
    metadata["contact_biases_V"][sweep.contact] = bias;
    for (const auto& goal : sweep.voltageGoals)
        metadata["contact_biases_V"][goal.contact] = goal.at(bias, sweep.start, sweep.stop);
    DDStateArchiveScope stateScope(std::move(metadata));
#endif
    writeDDSolutionState(path, solution, sweep.scaling);
}

#ifdef VELA_ENABLE_HDF5_STATE
namespace {
// A secant is meaningful only for the same device equations and accepted
// endpoint. Steps, sampling and output destinations may differ by segment.
std::string secantIdentity(nlohmann::json cfg, const DCSweepConfig& sweep,
                           Real bias, const DDSolution& current,
                           Real previousBias, const DDSolution& previous)
{
    for (auto& contact : cfg.at("contacts"))
        if (contact.at("name") == sweep.contact)
            contact["bias"] = bias;
    cfg.erase("output_csv");
    cfg.erase("runtime_log");
    cfg.erase("sweep");
    cfg["contact"] = sweep.contact;
    cfg["inputs"] = activeDDStateArchiveMetadata()->at("input_file_sha256");
    cfg["bias_V"] = bias;
    cfg["previous_bias_V"] = previousBias;
    std::string bytes = cfg.dump();
    for (const auto* state : {&current, &previous}) {
        if (state->stateVariables != "potential_density")
            throw std::invalid_argument("DCSweep: secant requires population states");
        for (const auto* v : {&state->psi, &state->phin, &state->phip, &state->n,
                              &state->p, &state->populationPsi}) {
            if (v->size())
                bytes.append(reinterpret_cast<const char*>(v->data()), v->size() * sizeof(Real));
        }
    }
    return stateSha256(bytes);
}
} // namespace
#endif

void SweepStateFiles::saveSecant(const nlohmann::json& cfg, const DDSolution& current,
                                 Real previousBias, const DDSolution& previous) const
{
#ifdef VELA_ENABLE_HDF5_STATE
    auto metadata = *activeDDStateArchiveMetadata();
    metadata["secant_sha256"] = secantIdentity(cfg, sweep, sweep.stop, current, previousBias, previous);
    DDStateArchiveScope scope(std::move(metadata));
    save(sweep.writeSecantFile, previous, previousBias, "accepted_predecessor");
#else
    throw std::invalid_argument("HDF5 state archives not enabled in this build");
#endif
}

std::pair<Real, DDSolution> SweepStateFiles::loadSecant(
    const nlohmann::json& cfg, const DDSolution& current) const
{
#ifdef VELA_ENABLE_HDF5_STATE
    const auto& context = *activeDDStateArchiveMetadata();
    const auto state = readStateArchive(sweep.resumeSecantFile, nodeCount,
                                        context.at("mesh_sha256").get<std::string>());
    const auto& meta = state.metadata;
    const Real bias = meta.at("bias_V");
    auto previous = restoreDDSolution(state, sweep.scaling);
    if (meta.at("state_role") != "accepted_predecessor" ||
        meta.at("potential_origin_V") != context.at("potential_origin_V") ||
        meta.at("bias_contact") != sweep.contact ||
        (sweep.start - bias) * (sweep.stop - sweep.start) <= 0 ||
        meta.at("secant_sha256") != secantIdentity(cfg, sweep, sweep.start, current, bias, previous))
        throw std::invalid_argument("DCSweep: incompatible accepted secant or endpoint");
    return {bias, std::move(previous)};
#else
    throw std::invalid_argument("HDF5 state archives not enabled in this build");
#endif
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
