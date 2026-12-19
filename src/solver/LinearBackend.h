#pragma once

#include <string_view>

namespace vela::detail {

// This table describes dispatch, not build/runtime availability. Vendor
// factories still validate the selected library, ordering and ABI.
enum class LinearRoute { SparseLU, UmfPack, Direct, Alternate, Elimination };

struct LinearBackend {
    std::string_view name;
    LinearRoute route;
    const char* reduced = nullptr;
    bool keepPsi = false;

    constexpr bool promoted() const noexcept {
        return name == "sparselu_long_double" ||
               (reduced && std::string_view(reduced) == "sparselu_long_double");
    }
    constexpr bool retainedReduction() const noexcept {
        return reduced && (std::string_view(reduced) == "umfpack" ||
                           std::string_view(reduced) == "pardiso_mkl");
    }
};

inline constexpr LinearBackend linearBackends[] = {
    {"sparselu", LinearRoute::SparseLU},
    {"umfpack", LinearRoute::UmfPack},
    {"umfpack_metis", LinearRoute::UmfPack},
    {"sparselu_long_double", LinearRoute::Direct},
    {"sparselu_metis", LinearRoute::Direct},
    {"pardiso_mkl", LinearRoute::Direct},
    {"mumps", LinearRoute::Direct},
    {"mumps_metis", LinearRoute::Direct},
    {"superlu_mt", LinearRoute::Direct},
    {"superlu_mt_metis", LinearRoute::Direct},
    {"strumpack", LinearRoute::Direct},
    {"sparseqr", LinearRoute::Alternate},
    {"bicgstab_ilut", LinearRoute::Alternate},
    {"gmres_ilut", LinearRoute::Alternate},
    {"simplicial_ldlt", LinearRoute::Alternate},
    {"sparselu_eliminated", LinearRoute::Elimination, "sparselu"},
    {"sparselu_eliminated_long_double", LinearRoute::Elimination, "sparselu_long_double"},
    {"umfpack_eliminated", LinearRoute::Elimination, "umfpack"},
    {"pardiso_mkl_eliminated", LinearRoute::Elimination, "pardiso_mkl"},
    {"pardiso_mkl_eliminated_keep_psi", LinearRoute::Elimination, "pardiso_mkl", true},
    {"sparselu_eliminated_keep_psi", LinearRoute::Elimination, "sparselu", true},
};

inline constexpr const LinearBackend* findLinearBackend(std::string_view name) noexcept {
    for (const auto& backend : linearBackends)
        if (backend.name == name) return &backend;
    return nullptr;
}

} // namespace vela::detail
