#include "vela/io/StateArchive.h"
#include "vela/io/ExtendedPopulationArchive.h"
#include "vela/core/Extended80Encoding.h"
#include <highfive/highfive.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <type_traits>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace vela {
namespace {
constexpr const char* schema = "vela.state/2";
constexpr std::uint64_t maxBytes = 1024ULL * 1024 * 1024;
const std::map<std::string, std::string> units{
    {"psi", "V"}, {"phin", "V"}, {"phip", "V"},
    {"electrons_m3", "m^-3"}, {"holes_m3", "m^-3"},
    {"electron_quantum_potential_V", "V"}, {"electron_quantum_potential_like_V", "V"},
    {"dg_electrostatic_potential_low_V", "V"},
    {"electron_qf_increment_V", "V"}, {"hole_qf_increment_V", "V"},
    {"electron_qf_reference_V", "V"}, {"hole_qf_reference_V", "V"},
    {"packed_psi", "1"}, {"packed_electron_qf_increment", "1"}, {"packed_hole_qf_increment", "1"},
    {"packed_psi_low", "1"}, {"packed_electron_qf_increment_low", "1"}, {"packed_hole_qf_increment_low", "1"},
    {"population_psi_normalized", "1"}, {"population_psi_low_normalized", "1"}, {"population_psi_low_V", "V"},
    {"population_electrons_low_internal", "internal_concentration"},
    {"population_holes_low_internal", "internal_concentration"},
    {"population_electrons_internal", "internal_concentration"},
    {"population_holes_internal", "internal_concentration"},
    {"temperature_K", "K"}};
[[noreturn]] void bad(const std::string& message) {
    throw std::runtime_error("HDF5 state: " + message);
}
bool hashValid(const std::string& hash) {
    return hash.size() == 64 && std::all_of(hash.begin(), hash.end(), [](char c) {
        return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f');
    });
}
void checkPath(const std::filesystem::path& path) {
    if (path.extension() != ".h5") bad("state path must end in .h5");
}
void dimensions(std::uint64_t count, std::uint64_t fields) {
    if (count == 0 || fields < 4 || fields > units.size() || count > maxBytes / (8 * fields))
        bad("invalid or oversized dimensions");
}
std::string textAttribute(const HighFive::File& file, const char* name) {
    const auto a = file.getAttribute(name);
    if (a.getSpace().getElementCount() != 1) bad(std::string("non-scalar attribute ") + name);
    return a.read<std::string>();
}
template<class Write, class Verify = std::nullptr_t>
void writeCheckpoint(const std::filesystem::path& path, Write write, Verify verify = nullptr) {
    if (!path.parent_path().empty()) std::filesystem::create_directories(path.parent_path());
    static std::atomic<std::uint64_t> sequence{0};
    auto temporary = path;
    temporary += ".tmp." + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) +
                 "." + std::to_string(sequence.fetch_add(1));
    if constexpr (!std::is_same_v<Verify, std::nullptr_t>)
        temporary += ".h5";
    try {
        {
            HighFive::File f(temporary.string(), HighFive::File::Create | HighFive::File::Excl);
            write(f);
            f.flush();
        }
        if constexpr (!std::is_same_v<Verify, std::nullptr_t>)
            verify(temporary);
#ifdef _WIN32
        if (!MoveFileExW(temporary.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH))
            bad("cannot replace checkpoint, Windows error " + std::to_string(GetLastError()));
#else
        std::filesystem::rename(temporary, path);
#endif
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        throw;
    }
}

} // namespace

void validateStateArchive(const StateArchive& s) {
    dimensions(s.nodeCount, s.fields.size());
    if (!s.metadata.is_object() || s.metadata.dump().size() > 65536) bad("invalid metadata");
    const auto mode = s.metadata.at("mode").get<std::string>();
    if (mode != "dd" && mode != "electrothermal") bad("unknown equation mode");
    if (!hashValid(s.metadata.at("mesh_sha256").get<std::string>())) bad("invalid mesh identity");
    if (!s.metadata.at("potential_origin_V").is_number() ||
        !std::isfinite(s.metadata.at("potential_origin_V").get<double>())) bad("invalid potential origin");
    for (const auto* name : {"psi", "phin", "phip"})
        if (!s.fields.contains(name)) bad(std::string("missing field ") + name);
    if (mode == "dd" && (!s.fields.contains("electrons_m3") || !s.fields.contains("holes_m3")))
        bad("DD densities required");
    if (s.fields.contains("electrons_m3") != s.fields.contains("holes_m3")) bad("partial density pair");
    if ((mode == "electrothermal") != s.fields.contains("temperature_K")) bad("temperature/mode mismatch");
    if (s.fields.contains("electron_quantum_potential_like_V") &&
        !s.fields.contains("electron_quantum_potential_V")) bad("partial quantum state");
    if (s.fields.contains("dg_electrostatic_potential_low_V") &&
        (mode != "dd" || !s.fields.contains("electron_quantum_potential_like_V") ||
         s.metadata.value("state_variables", std::string{}) != "potential_density"))
        bad("incomplete compensated DG state");
    std::size_t split = 0;
    for (const auto* name : {"electron_qf_increment_V", "hole_qf_increment_V",
                            "electron_qf_reference_V", "hole_qf_reference_V"})
        split += s.fields.contains(name);
    if (split != 0 && split != 4) bad("partial split quasi-Fermi state");
    std::size_t packed = 0, low = 0;
    for (const std::string name : {"packed_psi", "packed_electron_qf_increment", "packed_hole_qf_increment"}) {
        packed += s.fields.contains(name);
        low += s.fields.contains(name + "_low");
    }
    const bool scale = s.metadata.contains("packed_potential_scale_V");
    const bool splitSchema = s.metadata.contains("split_state_schema");
    const bool splitMesh = s.metadata.contains("split_mesh_fingerprint");
    if ((packed != 0 && packed != 3) || (low != 0 && low != 3) ||
        (packed != 0) != scale || (low && !packed) ||
        (low != 0) != splitSchema || (low != 0) != splitMesh)
        bad("incomplete packed DD state");
    if (packed) {
        if (mode != "dd" || split != 4 || !s.metadata.at("packed_potential_scale_V").is_number())
            bad("packed coordinates require a referenced DD state");
        const double value = s.metadata.at("packed_potential_scale_V");
        if (!std::isfinite(value) || value <= 0.) bad("invalid packed potential scale");
    }
    if (low && (s.metadata.at("split_state_schema") != "vela.split-dd-state.v1" ||
                !s.metadata.at("split_mesh_fingerprint").is_string() ||
                s.metadata.at("split_mesh_fingerprint").get<std::string>().empty()))
        bad("invalid split DD identity");
    for (const auto& [name, values] : s.fields) {
        if (!units.contains(name) || values.size() != s.nodeCount) bad("unknown or incomplete field " + name);
        if (!std::all_of(values.begin(), values.end(), [](double v) { return std::isfinite(v); }))
            bad("non-finite field " + name);
    }
    const bool en=s.fields.contains("population_electrons_internal"), hp=s.fields.contains("population_holes_internal");
    const bool populationSchema=s.metadata.contains("population_coordinate_schema");
    const bool concentrationScale=s.metadata.contains("population_concentration_m3_per_internal");
    if(en!=hp || en!=populationSchema || en!=concentrationScale)bad("incomplete population coordinates");
    if(en) {
        if(mode!="dd" || s.metadata.value("state_variables",std::string{})!="potential_density" || packed || split ||
           s.metadata.at("population_coordinate_schema")!="vela.population-coordinates.v1" ||
           !s.metadata.at("population_concentration_m3_per_internal").is_number())bad("invalid population coordinate metadata");
        const double factor=s.metadata.at("population_concentration_m3_per_internal");
        if(!(factor>0.) || !std::isfinite(factor))bad("invalid population concentration scale");
        for(const auto& pair:{std::pair{"population_electrons_internal","electrons_m3"},std::pair{"population_holes_internal","holes_m3"}})
            for(std::size_t i=0;i<s.nodeCount;++i) {
                const double value=s.fields.at(pair.first)[i],physical=value*factor;
                if(value<0. || !std::isfinite(physical) || physical!=s.fields.at(pair.second)[i])bad("population coordinates disagree with physical fields");
            }
    }
    const bool potential=s.fields.contains("population_psi_normalized");
    for(const char* name:{"population_potential_schema","population_potential_scale_V",
                         "population_potential_origin_V","population_potential_unit"})
        if(potential!=s.metadata.contains(name))bad("incomplete population potential coordinates");
    if(potential) {
        if(!en || s.metadata.at("population_potential_schema")!="vela.population-potential.v1" ||
           s.metadata.at("population_potential_unit")!="V" ||
           !s.metadata.at("population_potential_scale_V").is_number() ||
           !s.metadata.at("population_potential_origin_V").is_number())bad("invalid population potential identity");
        const double v0=s.metadata.at("population_potential_scale_V"),origin=s.metadata.at("population_potential_origin_V");
        if(!(v0>0.) || !std::isfinite(v0) || origin!=s.metadata.at("potential_origin_V").get<double>())
            bad("invalid population potential reference or scale");
        for(std::size_t i=0;i<s.nodeCount;++i) {
            const double physical=s.fields.at("population_psi_normalized")[i]*v0;
            if(!std::isfinite(physical) || physical!=s.fields.at("psi")[i])bad("population potential disagrees with physical field");
        }
    }
    const bool normalizedLow = s.fields.contains("population_psi_low_normalized");
    if (normalizedLow != s.metadata.contains("normalized_population_low_schema"))
        bad("missing or stale normalized population tail schema");
    const char* highs[] = {normalizedLow ? "population_psi_normalized" : "psi","population_electrons_internal","population_holes_internal"};
    const char* tails[] = {normalizedLow ? "population_psi_low_normalized" : "population_psi_low_V","population_electrons_low_internal",
                           "population_holes_low_internal"};
    if (normalizedLow) {
        if (s.fields.contains("population_psi_low_V") ||
            s.metadata.at("normalized_population_low_schema") != "vela.normalized-population-low.v1" ||
            !s.metadata.contains("authoritative_fields") ||
            s.metadata.at("authoritative_fields") != nlohmann::json::array(
                {highs[0], highs[1], highs[2], tails[0], tails[1], tails[2]}))
            bad("invalid normalized population tail metadata");
    }
    const int tailCount = std::count_if(std::begin(tails),std::end(tails),
        [&](const char* name) { return s.fields.contains(name); });
    if (tailCount) {
        if (tailCount != 3 || !en || potential != normalizedLow) bad("incomplete compensated population coordinates");
        for (int block = 0; block < 3; ++block) {
            const auto& high = s.fields.at(highs[block]);
            const auto& tail = s.fields.at(tails[block]);
            for (std::size_t i = 0; i < s.nodeCount; ++i)
                if (high[i] + tail[i] != high[i] || (block && high[i] == 0. && tail[i] != 0.))
                    bad("invalid compensated population coordinate pair");
        }
        for (std::size_t i = 0; i < s.nodeCount; ++i) {
            const bool noElectrons = s.fields.at(highs[1])[i] == 0.;
            const bool noHoles = s.fields.at(highs[2])[i] == 0.;
            if (noElectrons != noHoles)
                bad("inactive compensated population requires both carriers to be zero");
        }
    }
    if (split) for (std::size_t i = 0; i < s.nodeCount; ++i) {
        for (const auto& carrier : {std::string("electron"), std::string("hole")}) {
            const double value = s.fields.at(carrier == "electron" ? "phin" : "phip")[i];
            const double combined = s.fields.at(carrier + "_qf_reference_V")[i] +
                                    s.fields.at(carrier + "_qf_increment_V")[i];
            if (!std::isfinite(combined) || std::abs(value - combined) >
                32 * std::numeric_limits<double>::epsilon() * std::max({1., std::abs(value), std::abs(combined)}))
                bad("inconsistent split quasi-Fermi state");
        }
    }
    if (packed) {
        using Wide = boost::multiprecision::cpp_bin_float_100;
        const double scaleValue = s.metadata.at("packed_potential_scale_V");
        const char* names[] = {"packed_psi", "packed_electron_qf_increment", "packed_hole_qf_increment"};
        const char* physical[] = {"psi", "phin", "phip"};
        for (std::size_t i = 0; i < s.nodeCount; ++i) for (int block = 0; block < 3; ++block) {
            const std::string name = names[block];
            const Wide increment = (Wide(s.fields.at(name)[i]) +
                (low ? Wide(s.fields.at(name + "_low")[i]) : Wide(0))) * Wide(scaleValue);
            Wide value = increment;
            if (block) {
                const std::string carrier = block == 1 ? "electron" : "hole";
                if (static_cast<double>(increment) != s.fields.at(carrier + "_qf_increment_V")[i])
                    bad("inconsistent packed DD increment");
                value += Wide(s.fields.at(carrier + "_qf_reference_V")[i]);
            }
            if ((low || block == 0) && static_cast<double>(value) != s.fields.at(physical[block])[i])
                bad("inconsistent packed DD physical field");
        }
    }
}

void writeStateArchive(const std::filesystem::path& path, const StateArchive& state) {
    checkPath(path);
    validateStateArchive(state);
    writeCheckpoint(path, [&](HighFive::File& f) {
        f.createAttribute("schema", std::string(schema));
        f.createAttribute("node_count", state.nodeCount);
        f.createAttribute("metadata_json", state.metadata.dump());
        auto group = f.createGroup("fields");
        for (const auto& [name, values] : state.fields) {
            HighFive::AtomicType<double> diskType;
            if (H5Tset_order(diskType.getId(), H5T_ORDER_LE) < 0 ||
                H5Tequal(diskType.getId(), H5T_IEEE_F64LE) <= 0) bad("binary64 representation unavailable");
            auto d = group.createDataSet(name, HighFive::DataSpace({values.size()}), diskType);
            d.createAttribute("unit", units.at(name));
            d.write_raw(values.data());
        }
    });
}

StateArchive readStateArchive(const std::filesystem::path& path, std::uint64_t expected,
                              const std::string& mesh) {
    checkPath(path);
    if (!hashValid(mesh)) bad("expected mesh identity is required");
    if (std::filesystem::file_size(path) > maxBytes + 1024 * 1024) bad("file exceeds size limit");
    HighFive::File f(path.string(), HighFive::File::ReadOnly);
    if (textAttribute(f, "schema") != schema) bad("unsupported schema");
    StateArchive s;
    const auto countAttribute = f.getAttribute("node_count");
    const auto countType = countAttribute.getDataType();
    if (countAttribute.getSpace().getElementCount() != 1 || H5Tget_class(countType.getId()) != H5T_INTEGER ||
        H5Tget_size(countType.getId()) != 8 || H5Tget_sign(countType.getId()) != H5T_SGN_NONE)
        bad("node count must be scalar uint64");
    s.nodeCount = countAttribute.read<std::uint64_t>();
    if (s.nodeCount != expected) bad("node count mismatch");
    const auto rawMetadata = textAttribute(f, "metadata_json");
    if (rawMetadata.size() > 65536) bad("metadata too large");
    s.metadata = nlohmann::json::parse(rawMetadata);
    if (s.metadata.at("mesh_sha256") != mesh) bad("mesh identity mismatch");
    auto group = f.getGroup("fields");
    const auto names = group.listObjectNames();
    dimensions(s.nodeCount, names.size());
    for (const auto& name : names) {
        if (!units.contains(name)) bad("unknown field " + name);
        auto d = group.getDataSet(name);
        const auto type = d.getDataType();
        if (d.getDimensions() != std::vector<std::size_t>{static_cast<std::size_t>(s.nodeCount)} ||
            H5Tequal(type.getId(), H5T_IEEE_F64LE) <= 0) bad("field type or dimensions mismatch");
        if (d.getAttribute("unit").read<std::string>() != units.at(name)) bad("field unit mismatch");
        auto& values = s.fields[name];
        values.resize(s.nodeCount);
        d.read_raw(values.data());
    }
    validateStateArchive(s);
    return s;
}
namespace {

constexpr const char* extendedSchema = "vela.population-state/extended80/1";
constexpr const char* extendedMetalSchema = "vela.population-state/extended80/2";
constexpr const char* extendedQuantumSchema = "vela.population-state/extended80/3";
constexpr std::uint64_t maxExtendedNodes = (maxBytes / 16 - 6) / 3;

const char* extendedStateSchema(bool withMetal, bool withQuantum)
{
    if (withQuantum)
        return extendedQuantumSchema;
    return withMetal ? extendedMetalSchema : extendedSchema;
}

const char* extendedRole(ExtendedPopulationArchiveRole role) {
    switch (role) {
    case ExtendedPopulationArchiveRole::Accepted: return "accepted";
    case ExtendedPopulationArchiveRole::Diagnostic: return "diagnostic";
    }
    bad("invalid extended80 state role");
}

void requireExtendedIdentity(const ExtendedPopulationArchiveIdentity& identity) {
    if (!hashValid(identity.meshSha256) || !hashValid(identity.inputSha256))
        bad("mesh and solver input identities are required");
}

void validateExtendedState(const ExtendedPopulationState& state) {
    const auto count = state.coordinates.size();
    if (count <= 0 || count % 3 != 0 || static_cast<std::uint64_t>(count / 3) > maxExtendedNodes)
        bad("invalid extended80 population dimensions");
    if (static_cast<std::uint64_t>(state.metalFermiDrop_V.size()) > maxBytes / 16 - 6 - count ||
        !state.metalFermiDrop_V.allFinite())
        bad("invalid extended80 metal dimensions or values");
    const auto quantum = state.quantumPotential_V.size();
    if ((quantum && quantum != 2 * (count / 3)) ||
        static_cast<std::uint64_t>(quantum) > maxBytes / 16 - 6 - count - state.metalFermiDrop_V.size() ||
        !state.quantumPotential_V.allFinite())
        bad("invalid extended80 quantum dimensions or values");
    if (!state.coordinates.allFinite() || (state.coordinates.tail(2 * (count / 3)).array() < 0).any() ||
        !std::isfinite(state.potentialScale_V) || state.potentialScale_V <= 0 ||
        !std::isfinite(state.concentrationScale_m3) || state.concentrationScale_m3 <= 0 ||
        !std::isfinite(state.potentialOrigin_V) || !std::isfinite(state.deviceBias_V) ||
        !std::isfinite(state.supplyBias_V) || !std::isfinite(state.drainCurrent_A_per_um))
        bad("invalid extended80 population values or scale");
}

std::vector<std::uint64_t> extendedStateWords(const ExtendedPopulationState& state)
{
    const auto size = static_cast<std::size_t>(state.coordinates.size());
    std::vector<std::uint64_t> words;
    words.reserve(2 * (size + 6 + state.metalFermiDrop_V.size() + state.quantumPotential_V.size()));
    const auto append = [&](long double value) {
        const auto pair = encodeExtended80(value);
        words.insert(words.end(), pair.begin(), pair.end());
    };
    for (const auto value : {state.potentialScale_V, state.potentialOrigin_V, state.concentrationScale_m3,
                            state.deviceBias_V, state.supplyBias_V, state.drainCurrent_A_per_um})
        append(value);
    for (Eigen::Index i = 0; i < state.coordinates.size(); ++i) append(state.coordinates[i]);
    for (Eigen::Index i = 0; i < state.metalFermiDrop_V.size(); ++i) append(state.metalFermiDrop_V[i]);
    for (Eigen::Index i = 0; i < state.quantumPotential_V.size(); ++i) append(state.quantumPotential_V[i]);
    return words;
}

} // namespace

void writeExtendedPopulationArchive(const std::filesystem::path& path,
                                    const ExtendedPopulationState& state,
                                    const ExtendedPopulationArchiveIdentity& identity) {
    requireExtended80Format();
    checkPath(path);
    validateExtendedState(state);
    requireExtendedIdentity(identity);
    const auto size = static_cast<std::size_t>(state.coordinates.size());
    const auto metalSize = static_cast<std::size_t>(state.metalFermiDrop_V.size());
    const bool withQuantum = state.quantumPotential_V.size() != 0;
    const auto words = extendedStateWords(state);
    const auto rows = words.size() / 2;
    const auto write = [&](HighFive::File& file) {
        file.createAttribute("schema", std::string(extendedStateSchema(metalSize != 0, withQuantum)));
        file.createAttribute("mesh_sha256", identity.meshSha256);
        file.createAttribute("input_sha256", identity.inputSha256);
        file.createAttribute("role", std::string(extendedRole(identity.role)));
        HighFive::AtomicType<std::uint64_t> diskType;
        if (H5Tset_order(diskType.getId(), H5T_ORDER_LE) < 0 ||
            H5Tequal(diskType.getId(), H5T_STD_U64LE) <= 0)
            bad("uint64 representation unavailable");
        HighFive::DataSetCreateProps properties;
        properties.add(HighFive::Chunking(std::min(rows, std::size_t{1024}), std::size_t{2}));
        if (H5Pset_fletcher32(properties.getId()) < 0)
            bad("cannot enable extended80 state checksum");
        auto data = file.createDataSet("state_words", HighFive::DataSpace({rows, 2}),
                                       diskType, properties);
        data.write_raw(words.data());
    };
    if (identity.role == ExtendedPopulationArchiveRole::Accepted) {
        writeCheckpoint(path, write, [&](const std::filesystem::path& pending) {
            const auto recovered = readExtendedPopulationArchive(pending, size / 3, identity, metalSize, withQuantum);
            if (extendedStateWords(recovered) != words)
                bad("accepted extended80 state failed exact readback");
        });
    } else {
        writeCheckpoint(path, write);
    }
}

ExtendedPopulationState readExtendedPopulationArchive(const std::filesystem::path& path,
                                                      std::uint64_t expectedNodes,
                                                      const ExtendedPopulationArchiveIdentity& expectedIdentity,
                                                      std::uint64_t expectedMetalNodes,
                                                      bool expectQuantumFields) {
    requireExtended80Format();
    checkPath(path);
    requireExtendedIdentity(expectedIdentity);
    if (!expectedNodes || expectedNodes > maxExtendedNodes) bad("invalid expected node count");
    const auto count = static_cast<std::size_t>(3 * expectedNodes);
    if (expectedMetalNodes > maxBytes / 16 - 6 - count) bad("invalid expected metal node count");
    const auto quantumCount = expectQuantumFields ? static_cast<std::size_t>(2 * expectedNodes) : 0U;
    if (quantumCount > maxBytes / 16 - 6 - count - expectedMetalNodes)
        bad("invalid expected quantum field sizes");
    if (std::filesystem::file_size(path) > maxBytes + maxBytes / 16)
        bad("file exceeds size limit");
    HighFive::File file(path.string(), HighFive::File::ReadOnly);
    if (textAttribute(file, "schema") != extendedStateSchema(expectedMetalNodes != 0, expectQuantumFields))
        bad("unsupported extended80 population schema for expected fields");
    if (textAttribute(file, "mesh_sha256") != expectedIdentity.meshSha256) bad("mesh identity mismatch");
    if (textAttribute(file, "input_sha256") != expectedIdentity.inputSha256) bad("solver input identity mismatch");
    if (textAttribute(file, "role") != extendedRole(expectedIdentity.role)) bad("state role mismatch");
    auto data = file.getDataSet("state_words");
    const auto rows = count + 6 + static_cast<std::size_t>(expectedMetalNodes) + quantumCount;
    if (data.getDimensions() != std::vector<std::size_t>{rows, 2} ||
        H5Tequal(data.getDataType().getId(), H5T_STD_U64LE) <= 0)
        bad("extended80 population type or dimensions mismatch");
    std::vector<std::uint64_t> words(2 * rows);
    data.read_raw(words.data());
    std::size_t i = 0;
    const auto next = [&]() {
        const auto value = decodeExtended80({words.at(i), words.at(i + 1)});
        i += 2;
        return value;
    };
    ExtendedPopulationState state;
    state.potentialScale_V = next();
    state.potentialOrigin_V = next();
    state.concentrationScale_m3 = next();
    state.deviceBias_V = next();
    state.supplyBias_V = next();
    state.drainCurrent_A_per_um = next();
    state.coordinates.resize(count);
    for (Eigen::Index k = 0; k < state.coordinates.size(); ++k)
        state.coordinates[k] = next();
    state.metalFermiDrop_V.resize(expectedMetalNodes);
    for (Eigen::Index k = 0; k < state.metalFermiDrop_V.size(); ++k)
        state.metalFermiDrop_V[k] = next();
    state.quantumPotential_V.resize(quantumCount);
    for (Eigen::Index k = 0; k < state.quantumPotential_V.size(); ++k)
        state.quantumPotential_V[k] = next();
    validateExtendedState(state);
    return state;
}

} // namespace vela
