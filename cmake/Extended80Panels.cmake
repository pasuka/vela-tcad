# Only the two tested Eigen 5.0.1 layouts are supported. Generate a private
# include tree for the entire extended80 target (including consumers) so that
# every translation unit sees the same inline definitions. Never edit Eigen.
function(vela_extended80_panels target)
    include(CheckCXXSourceCompiles)
    check_cxx_source_compiles([=[
        #if !defined(__x86_64__) || !defined(__GNUC__) || defined(__FAST_MATH__)
        #error Unsupported floating point environment
        #endif
        static_assert(sizeof(long double) == 16);
        int main() {}
    ]=] VELA_NATIVE_X87_LAYOUT)
    if(NOT VELA_NATIVE_X87_LAYOUT)
        message(STATUS "Extended80: using stock Eigen panels on this platform")
        return()
    endif()
    get_target_property(roots Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
    set(products "Eigen/src/Core/products")
    foreach(root IN LISTS roots)
        if(EXISTS "${root}/${products}/GeneralBlockPanelKernel.h" AND
           EXISTS "${root}/${products}/GeneralMatrixMatrix.h")
            set(eigen_root "${root}")
            break()
        endif()
    endforeach()
    if(NOT eigen_root)
        message(STATUS "Extended80: Eigen layout unavailable, using stock panels")
        return()
    endif()
    foreach(header GeneralBlockPanelKernel GeneralMatrixMatrix)
        set(path "${eigen_root}/${products}/${header}.h")
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${path}")
        file(SHA256 "${path}" ${header}_sha)
        file(READ "${path}" ${header})
    endforeach()
    if(NOT GeneralBlockPanelKernel_sha STREQUAL "92cd0888411b442a7fbf7c017844d5771e0d1cb1041720948249a206029b5cb8" OR
       NOT GeneralMatrixMatrix_sha STREQUAL "ea6c717c19094881634f76c20664580d1d532d8dc2d8eb848d79d49f8c75381e")
        message(STATUS "Extended80: unverified Eigen headers, using stock panels")
        return()
    endif()

    set(pack [=[
          if constexpr (std::is_same_v<LhsScalar, long double> &&
                        std::is_same_v<RhsScalar, long double> &&
                        LhsStorageOrder == ColMajor && !ConjugateLhs &&
                        Traits::mr == 2 && Traits::nr == 4 && Traits::LhsProgress == 1 &&
                        unpacket_traits<typename Traits::LhsPacket4Packing>::size == 1) {
            if (auto* stats = ::vela::detail::panel::current) {
              ++stats->packs;
              ::vela::detail::panel::packLeft(blockA, lhs_ + i2 + k2 * lhsStride, lhsStride, actual_kc, actual_mc);
            } else pack_lhs(blockA, lhs.getSubMapper(i2, k2), actual_kc, actual_mc);
          } else pack_lhs(blockA, lhs.getSubMapper(i2, k2), actual_kc, actual_mc);
]=])
    set(tile [=[
          if constexpr (std::is_same_v<LhsScalar, long double> &&
                        std::is_same_v<RhsScalar, long double> &&
                        std::is_same_v<ResScalar, long double> && !ConjugateLhs && !ConjugateRhs &&
                        mr == 2 && nr == 4 && LhsProgress == 1 && RhsProgress == 1 &&
                        Traits::ResPacketSize == 1) {
            if (auto* stats = ::vela::detail::panel::current; stats && &res(1,0) == &res(0,0)+1) {
              ++stats->tiles;
              const auto* a = blockA + i * strideA + 2 * offsetA;
              const auto* b = blockB + j2 * strideB + 4 * offsetB;
              ::vela::detail::panel::halfTile(a, b, &res(i,j2), &res(i,j2+1), depth, alpha);
              ::vela::detail::panel::halfTile(a, b+2, &res(i,j2+2), &res(i,j2+3), depth, alpha);
              continue;
            }
          }
]=])
    set(anchor "          // We selected a 2*Traits::LhsProgress x nr micro block of res which is entirely")
    string(REPLACE "${anchor}" "${tile}${anchor}" kernel "${GeneralBlockPanelKernel}")
    string(REPLACE "          pack_lhs(blockA, lhs.getSubMapper(i2, k2), actual_kc, actual_mc);"
        "${pack}" gemm "${GeneralMatrixMatrix}")
    if(kernel STREQUAL GeneralBlockPanelKernel OR gemm STREQUAL GeneralMatrixMatrix)
        message(FATAL_ERROR "Extended80 Eigen integration did not match both panel operations")
    endif()
    set(out "${CMAKE_CURRENT_BINARY_DIR}/extended80-panels")
    file(COPY "${eigen_root}/Eigen" DESTINATION "${out}"
        PATTERN "GeneralBlockPanelKernel.h" EXCLUDE PATTERN "GeneralMatrixMatrix.h" EXCLUDE)
    set(prefix "#include <vela/solver/detail/ExtendedPanel.h>\n")
    file(CONFIGURE OUTPUT "${out}/${products}/GeneralBlockPanelKernel.h" CONTENT "@prefix@@kernel@" @ONLY)
    file(CONFIGURE OUTPUT "${out}/${products}/GeneralMatrixMatrix.h" CONTENT "@prefix@@gemm@" @ONLY)
    target_include_directories(${target} SYSTEM BEFORE PUBLIC "${out}")
    target_compile_definitions(${target} PUBLIC VELA_EXTENDED80_X87_PANELS=1)
    message(STATUS "Extended80: x87 2x2 scheduling and memcpy left packing enabled")
endfunction()
