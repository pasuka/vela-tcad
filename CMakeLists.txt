cmake_minimum_required(VERSION 3.21)
if(POLICY CMP0207)
    cmake_policy(SET CMP0207 NEW)
endif()
if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()
project(vela-tcad VERSION 0.1.0 LANGUAGES C CXX)

# ---------------------------------------------------------------------------
# C++20
# ---------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ---------------------------------------------------------------------------
# Dependencies (installed system packages)
# ---------------------------------------------------------------------------

# Eigen keeps the Eigen3 package/target names in the 5.x series.
find_package(Eigen3 5.0.1...<6 QUIET NO_MODULE)
if(NOT TARGET Eigen3::Eigen)
    include(FetchContent)
    FetchContent_Declare(vela_eigen
        URL https://gitlab.com/libeigen/eigen/-/archive/5.0.1/eigen-5.0.1.tar.gz
        URL_HASH SHA256=e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec
        # The release includes Eigen/Version. Use headers only, without adding
        # upstream tests, BLAS/LAPACK builds or installation rules.
        SOURCE_SUBDIR Eigen)
    FetchContent_MakeAvailable(vela_eigen)
    add_library(vela_eigen_headers INTERFACE)
    add_library(Eigen3::Eigen ALIAS vela_eigen_headers)
    target_include_directories(vela_eigen_headers SYSTEM INTERFACE ${vela_eigen_SOURCE_DIR})
    target_compile_features(vela_eigen_headers INTERFACE cxx_std_14)
    message(STATUS "Eigen headers: pinned 5.0.1")
else()
    message(STATUS "Eigen headers: installed ${Eigen3_VERSION}")
endif()

# nlohmann/json (header-only JSON)
find_package(nlohmann_json REQUIRED)

# System Boost.Multiprecision and PFR; field-name reflection needs Boost >=1.84.
# Some distro packages ship PFR headers without a boost_pfr CMake component.
# Neither PFR nor Multiprecision needs a separately linked library. Check the
# actual reflection API instead of requiring that optional package metadata.
find_package(Boost 1.84 CONFIG REQUIRED)
include(CMakePushCheckState)
include(CheckCXXSourceCompiles)
cmake_push_check_state(RESET)
set(CMAKE_REQUIRED_LIBRARIES Boost::headers)
# Recheck after dependency/toolchain changes in an existing build directory.
unset(VELA_BOOST_PFR_HEADERS_WORK CACHE)
check_cxx_source_compiles([=[
    #include <boost/pfr/core.hpp>
    #include <boost/pfr/core_name.hpp>
    #include <boost/multiprecision/cpp_dec_float.hpp>
    struct Fields { double value; int count; };
    static_assert(boost::pfr::get_name<0, Fields>() == "value");
    int main() {
        Fields fields{1.0, 2};
        boost::pfr::for_each_field(fields, [](const auto&, auto) {});
        boost::multiprecision::cpp_dec_float_50 value = fields.value;
        return value == 1 ? 0 : 1;
    }
]=] VELA_BOOST_PFR_HEADERS_WORK)
cmake_pop_check_state()
if(NOT VELA_BOOST_PFR_HEADERS_WORK)
    message(FATAL_ERROR
        "System Boost must provide working PFR field-name reflection and Multiprecision headers. "
        "Install Boost >=1.84 development headers (libboost-dev on Ubuntu 26.04), "
        "including boost/pfr/core_name.hpp, and use a supported C++20 compiler. "
        "See the CMake configure log for the compile error; no boost_pfr package config is required.")
endif()
message(STATUS "Boost headers and PFR: installed ${Boost_VERSION}")

# spdlog (logging): prefer system package, fallback to FetchContent
find_package(spdlog CONFIG QUIET)
if(NOT spdlog_FOUND)
    include(FetchContent)
    set(SPDLOG_BUILD_EXAMPLE OFF CACHE BOOL "" FORCE)
    set(SPDLOG_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(SPDLOG_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    set(SPDLOG_BUILD_BENCH OFF CACHE BOOL "" FORCE)
    set(SPDLOG_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)
    set(SPDLOG_FMT_EXTERNAL OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(
        spdlog
        URL https://github.com/gabime/spdlog/archive/refs/tags/v1.14.1.tar.gz
    )
    FetchContent_MakeAvailable(spdlog)
endif()

# Catch2 v3 (unit test framework)
find_package(Catch2 3 REQUIRED)
find_package(Python3 REQUIRED COMPONENTS Interpreter)
set(VELA_SOURCE_REVISION "" CACHE STRING
    "Verified source commit for source archives or cross-host worktree builds")

# C9 launcher layout: vela[.exe] next to bin/vela_sdevice.pyz. The archive
# includes schemas and default parameters and needs only Python's stdlib.
file(GLOB_RECURSE VELA_SDEVICE_ARCHIVE_INPUTS CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/scripts/vela_sdevice/*.py"
    "${CMAKE_CURRENT_SOURCE_DIR}/schemas/*.json"
    "${CMAKE_CURRENT_SOURCE_DIR}/configs/schema/*.json"
    "${CMAKE_CURRENT_SOURCE_DIR}/share/vela/materials/*")
add_custom_target(vela_sdevice_pyz ALL
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/scripts/build_vela_sdevice_pyz.py"
            --out "${CMAKE_CURRENT_BINARY_DIR}/bin/vela_sdevice.pyz"
            --source-revision "${VELA_SOURCE_REVISION}"
    BYPRODUCTS "${CMAKE_CURRENT_BINARY_DIR}/bin/vela_sdevice.pyz"
    DEPENDS ${VELA_SDEVICE_ARCHIVE_INPUTS}
        scripts/build_vela_sdevice_pyz.py scripts/sentaurus_parameter_ir.py
        scripts/sentaurus_parameter_map.py scripts/compare_sentaurus_tdr_tdx.py
        scripts/convert_tcad_export.py CMakeLists.txt
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    COMMENT "Packaging SDevice frontend with current Git revision" VERBATIM)

set(VELA_PHYSICAL_CONSTANTS_PROFILE "sentaurus_u2022_12" CACHE STRING "Physical constants contract: codata2018 or sentaurus_u2022_12")
set_property(CACHE VELA_PHYSICAL_CONSTANTS_PROFILE PROPERTY STRINGS codata2018 sentaurus_u2022_12)
if(NOT VELA_PHYSICAL_CONSTANTS_PROFILE MATCHES "^(codata2018|sentaurus_u2022_12)$")
    message(FATAL_ERROR "Unknown VELA_PHYSICAL_CONSTANTS_PROFILE: ${VELA_PHYSICAL_CONSTANTS_PROFILE}")
endif()
message(STATUS "Physical constants profile: ${VELA_PHYSICAL_CONSTANTS_PROFILE}")
option(VELA_ENABLE_PYTHON "Build the pybind11 Python API" OFF)
option(VELA_ENABLE_HDF5 "Build Sentaurus HDF5/TDR import tools when HDF5 is available" ON)
option(VELA_ENABLE_HDF5_STATE "Build required HDF5/HighFive restart storage" ON)
if(NOT VELA_ENABLE_HDF5_STATE)
    message(FATAL_ERROR "Production state storage requires VELA_ENABLE_HDF5_STATE=ON")
endif()
option(VELA_ENABLE_GPROF "Instrument Vela targets for GNU gprof" OFF)
option(VELA_ENABLE_LTO "Enable conservative link-time optimization for Vela targets" OFF)
option(VELA_ENABLE_UMFPACK "Use SuiteSparse UMFPACK for robust bordered solves when available" ON)
set(_vela_mkl_pardiso_default OFF)
if(WIN32 OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(_vela_mkl_pardiso_default ON)
endif()
option(VELA_ENABLE_MKL_PARDISO "Build the oneMKL PARDISO runtime backend" ${_vela_mkl_pardiso_default})
unset(_vela_mkl_pardiso_default)
option(VELA_ENABLE_METIS "Enable optional METIS ordering experiments" ON)
option(VELA_ENABLE_MUMPS "Enable optional OpenMP MUMPS direct solver" ON)
option(VELA_ENABLE_SUPERLU_MT "Enable optional OpenMP SuperLU_MT direct solver" ON)
option(VELA_ENABLE_STRUMPACK "Enable optional uncompressed STRUMPACK direct solver" ON)
if(VELA_ENABLE_STRUMPACK)
    find_package(STRUMPACK CONFIG QUIET)
endif()
if(VELA_ENABLE_SUPERLU_MT)
    find_path(VELA_SUPERLU_MT_INCLUDE NAMES superlu_mt/slu_mt_ddefs.h)
    find_library(VELA_SUPERLU_MT_LIBRARY NAMES superlu_mt_OPENMP)
endif()
if(VELA_ENABLE_MUMPS)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(VELA_MUMPS QUIET IMPORTED_TARGET mumps-dto)
    endif()
endif()
if(VELA_ENABLE_METIS)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(VELA_METIS QUIET IMPORTED_TARGET metis)
    endif()
    if(TARGET PkgConfig::VELA_METIS)
        set(VELA_METIS_TARGET PkgConfig::VELA_METIS)
    else()
        # Ubuntu's development package need not provide metis.pc.
        find_path(VELA_METIS_INCLUDE_DIR NAMES metis.h)
        find_library(VELA_METIS_LIBRARY NAMES metis)
        if(VELA_METIS_INCLUDE_DIR AND VELA_METIS_LIBRARY)
            add_library(vela_metis INTERFACE)
            target_include_directories(vela_metis INTERFACE ${VELA_METIS_INCLUDE_DIR})
            target_link_libraries(vela_metis INTERFACE ${VELA_METIS_LIBRARY})
            set(VELA_METIS_TARGET vela_metis)
        endif()
    endif()
endif()
set(VELA_SPARSELU_ORDERING "COLAMD" CACHE STRING
    "Eigen SparseLU column ordering (COLAMD or AMD)")
set_property(CACHE VELA_SPARSELU_ORDERING PROPERTY STRINGS COLAMD AMD)

# Keep MinGW-built command-line tools directly runnable from Explorer and from
# shells that have not inherited the MSYS2 UCRT64 PATH.  CMake knows about
# package DLLs, but the compiler runtime DLLs are implicit link dependencies,
# so stage the small runtime set next to every executable in the single-config
# build directory.
if(MINGW)
    get_filename_component(VELA_MINGW_RUNTIME_DIR "${CMAKE_CXX_COMPILER}" DIRECTORY)

    # An absolute gcc/g++ path does not help cc1/cc1plus find the UCRT64 DLLs
    # when a build is launched from Explorer or a plain PowerShell session.
    # Wrap compile commands so already-configured build trees remain usable
    # without requiring a machine-wide or per-shell PATH modification.  Keep
    # an explicitly supplied launcher (for example ccache) untouched.
    set(VELA_UCRT64_COMPILER_LAUNCHER
        "${CMAKE_CURRENT_SOURCE_DIR}/scripts/with_ucrt64_path.cmd")
    if(NOT CMAKE_C_COMPILER_LAUNCHER)
        set(CMAKE_C_COMPILER_LAUNCHER
            "${VELA_UCRT64_COMPILER_LAUNCHER}"
            CACHE FILEPATH "Launcher that supplies the MSYS2 UCRT64 compiler PATH")
    endif()
    if(NOT CMAKE_CXX_COMPILER_LAUNCHER)
        set(CMAKE_CXX_COMPILER_LAUNCHER
            "${VELA_UCRT64_COMPILER_LAUNCHER}"
            CACHE FILEPATH "Launcher that supplies the MSYS2 UCRT64 compiler PATH")
    endif()
    if(NOT CMAKE_C_LINKER_LAUNCHER)
        set(CMAKE_C_LINKER_LAUNCHER
            "${VELA_UCRT64_COMPILER_LAUNCHER}"
            CACHE FILEPATH "Launcher that supplies the MSYS2 UCRT64 linker PATH")
    endif()
    if(NOT CMAKE_CXX_LINKER_LAUNCHER)
        set(CMAKE_CXX_LINKER_LAUNCHER
            "${VELA_UCRT64_COMPILER_LAUNCHER}"
            CACHE FILEPATH "Launcher that supplies the MSYS2 UCRT64 linker PATH")
    endif()

    foreach(_vela_runtime_dll IN ITEMS
        libgcc_s_seh-1.dll
        libstdc++-6.dll
        libwinpthread-1.dll
        libspdlog-1.17.dll
    )
        find_file(_vela_runtime_path_${_vela_runtime_dll}
            NAMES ${_vela_runtime_dll}
            PATHS "${VELA_MINGW_RUNTIME_DIR}"
            NO_DEFAULT_PATH
            REQUIRED)
        configure_file(
            "${_vela_runtime_path_${_vela_runtime_dll}}"
            "${CMAKE_CURRENT_BINARY_DIR}/${_vela_runtime_dll}"
            COPYONLY)
    endforeach()
endif()

if(VELA_ENABLE_GPROF AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "VELA_ENABLE_GPROF requires the GNU C++ compiler")
endif()
if(VELA_ENABLE_GPROF AND VELA_ENABLE_LTO)
    message(FATAL_ERROR "VELA_ENABLE_GPROF and VELA_ENABLE_LTO cannot be enabled together")
endif()
if(VELA_ENABLE_LTO AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "VELA_ENABLE_LTO currently requires the GNU C++ compiler")
endif()

if(VELA_ENABLE_HDF5 OR VELA_ENABLE_HDF5_STATE)
    find_package(hdf5 CONFIG QUIET)
    if(TARGET hdf5-shared)
        set(VELA_HDF5_TARGET hdf5-shared)
    elseif(TARGET hdf5-static)
        set(VELA_HDF5_TARGET hdf5-static)
    else()
        find_package(HDF5 QUIET COMPONENTS C)
        if(TARGET HDF5::HDF5)
            set(VELA_HDF5_TARGET HDF5::HDF5)
        else()
            set(VELA_HDF5_TARGET "")
        endif()
    endif()

    if(VELA_HDF5_TARGET)
        message(STATUS "HDF5 library detected via ${VELA_HDF5_TARGET}; TDR import option=${VELA_ENABLE_HDF5}")
    else()
        message(STATUS "Sentaurus HDF5/TDR import disabled: HDF5 package not found")
    endif()
endif()

if(VELA_ENABLE_UMFPACK)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        # SuiteSparse 7 distro packages also use uppercase .pc filenames.
        pkg_search_module(UMFPACK QUIET IMPORTED_TARGET umfpack UMFPACK)
        pkg_search_module(SPQR QUIET IMPORTED_TARGET spqr SPQR)
        pkg_search_module(CHOLMOD QUIET IMPORTED_TARGET cholmod CHOLMOD)
    endif()
    if(TARGET PkgConfig::SPQR)
        message(STATUS "SuiteSparse SPQR bordered solver enabled")
    else()
        message(STATUS "SuiteSparse SPQR bordered solver disabled: package not found")
    endif()
    if(TARGET PkgConfig::UMFPACK)
        message(STATUS "SuiteSparse UMFPACK bordered solver enabled")
    else()
        message(STATUS "SuiteSparse UMFPACK bordered solver disabled: package not found")
    endif()
endif()

if(MINGW AND (TARGET PkgConfig::UMFPACK OR TARGET PkgConfig::SPQR
        OR TARGET PkgConfig::VELA_MUMPS
        OR (VELA_ENABLE_SUPERLU_MT AND VELA_SUPERLU_MT_LIBRARY)
        OR (VELA_ENABLE_STRUMPACK AND TARGET STRUMPACK::strumpack)))
    set(_vela_suitesparse_runtime_dlls
        libsuitesparseconfig.dll
        libopenblas.dll
        libgomp-1.dll
        libgfortran-5.dll
        libquadmath-0.dll)
    if(TARGET PkgConfig::UMFPACK)
        list(APPEND _vela_suitesparse_runtime_dlls
            libumfpack.dll
            libamd.dll)
    endif()
    if(TARGET PkgConfig::SPQR)
        list(APPEND _vela_suitesparse_runtime_dlls
            libspqr.dll
            libcholmod.dll
            libamd.dll
            libcamd.dll
            libccolamd.dll
            libcolamd.dll)
    endif()
    list(REMOVE_DUPLICATES _vela_suitesparse_runtime_dlls)
    foreach(_vela_runtime_dll IN LISTS _vela_suitesparse_runtime_dlls)
        find_file(_vela_runtime_path_${_vela_runtime_dll}
            NAMES ${_vela_runtime_dll}
            PATHS "${VELA_MINGW_RUNTIME_DIR}"
            NO_DEFAULT_PATH
            REQUIRED)
        configure_file(
            "${_vela_runtime_path_${_vela_runtime_dll}}"
            "${CMAKE_CURRENT_BINARY_DIR}/${_vela_runtime_dll}"
            COPYONLY)
    endforeach()
endif()

# ---------------------------------------------------------------------------
# Library: vela_core
# ---------------------------------------------------------------------------
# pkg-config may emit <prefix>/bin/../include. Normalize it so CMake recognizes
# the compiler's implicit include root and does not move it ahead of <cmath>.
# An explicit -isystem for that root breaks GCC's #include_next <math.h>.
if(MINGW)
    foreach(_target PkgConfig::UMFPACK PkgConfig::SPQR PkgConfig::CHOLMOD PkgConfig::VELA_METIS)
        if(TARGET ${_target})
            get_target_property(_includes ${_target} INTERFACE_INCLUDE_DIRECTORIES)
            if(_includes)
                set(_normalized_includes)
                foreach(_dir IN LISTS _includes)
                    cmake_path(NORMAL_PATH _dir OUTPUT_VARIABLE _normalized_dir)
                    list(APPEND _normalized_includes "${_normalized_dir}")
                endforeach()
                set_property(TARGET ${_target} PROPERTY INTERFACE_INCLUDE_DIRECTORIES "${_normalized_includes}")
            endif()
        endif()
    endforeach()
endif()
add_library(vela_core STATIC
    src/boundary/BoundaryCondition.cpp
    src/core/ScalingSystem.cpp
    src/core/PerformanceProfiler.cpp
    src/core/RuntimeLog.cpp
    src/core/UnitScaling.cpp
    src/core/UnitScalingSystem.cpp
    src/material/Material.cpp
    src/material/MaterialDatabase.cpp
    src/mesh/DeviceMesh.cpp
    src/mesh/BoxGeometryBuilder.cpp
    src/io/MeshReader.cpp
    src/io/VTKWriter.cpp
    src/io/VtuWriter.cpp
    src/io/CSVWriter.cpp
    src/io/CsvUtils.cpp
    src/io/DDSolutionCsv.cpp
    src/io/DDSolutionFile.cpp
    src/physics/DopingModel.cpp
    src/physics/CarrierStatistics.cpp
    src/physics/DensityGradientQuantumPotential.cpp
    src/physics/DensityGradientDiagnostics.cpp
    src/physics/DensityGradientBox.cpp
    src/physics/BandToBandTunnelingModel.cpp
    src/physics/NonlocalPathBandToBand.cpp
    src/physics/NonlocalPathGeometry.cpp
    src/physics/NonlocalPathPhononKernel.cpp
    src/physics/NonlocalPathSourceAssembly.cpp
    src/physics/NonlocalPathCellSource.cpp
    src/physics/SRHRecombination.cpp
    src/physics/MobilityModel.cpp
    src/physics/SlotIALMobility.cpp
    src/physics/IalMobility.cpp
    src/physics/IalHighFieldMobility.cpp
    src/physics/SiliconThermalPhysics.cpp
    src/physics/IalInterfaceGeometry.cpp
    src/equation/IalElementMobility.cpp
    src/equation/IalElementAvalanche.cpp
    src/equation/BvMethodsCoupledRuntime.cpp
    src/equation/LegacyPopulationRuntime.cpp
    src/equation/IalTransport.cpp
    src/equation/IalPopulationContinuity.cpp
    src/equation/ExtendedBoltzmannMaterials.cpp
    src/physics/RecombinationModel.cpp
    src/physics/ImpactIonizationModel.cpp
    src/physics/BandgapNarrowing.cpp
    src/equation/PoissonAssembler.cpp
    src/equation/LatticeHeatAssembler.cpp
    src/equation/LatticeBandEdgeWork.cpp
    src/equation/ElectrothermalAssembler.cpp
    src/equation/DDAssembler.cpp
    src/equation/NodeBandData.cpp
    src/equation/BandToBandSource.cpp
    src/equation/BVProcessProbe.cpp
    src/equation/FixedStateOperatorAudit.cpp
    src/discretization/Bernoulli.cpp
    src/discretization/ScharfetterGummel.cpp
    src/discretization/ThermalSgCurrent.cpp
    src/solver/LinearSolver.cpp
    src/solver/ExtendedSparseLu.cpp
    src/solver/EftLinearDefect.cpp
    src/solver/ConstraintElimination.cpp
    src/solver/GummelSolver.cpp
    src/solver/SolutionValidation.cpp
    src/post/ContactCurrent.cpp
    src/post/ElectricFieldDiagnostics.cpp
    src/post/PathIonizationIntegral.cpp
    src/post/TerminalCharge.cpp
    src/post/StoredCharge.cpp
    src/solver/NewtonSolver.cpp
    src/solver/NewtonState.cpp
    src/solver/NewtonConvergence.cpp
    src/solver/NewtonStepControl.cpp
    src/solver/NewtonLinearSystem.cpp
    src/solver/NewtonArclength.cpp
    src/solver/NewtonDiagnostics.cpp
    src/solver/NewtonConfig.cpp
    src/solver/NewtonProblem.cpp
    src/solver/GlobalContinuityAudit.cpp
    src/solver/PopulationNewtonSolver.cpp
    src/equation/AssemblyThreadBudget.cpp
    src/equation/CoupledDDAssembler.cpp
    src/equation/CoupledDDState.cpp
    src/equation/CoupledDDKernels.cpp
    src/equation/CoupledDDJacobianPattern.cpp
    src/equation/CoupledDDDiagnostics.cpp
    src/equation/RegionalRecombination.cpp
    src/equation/CoupledDDSources.cpp
    src/equation/CoupledDDJacobian.cpp
    src/equation/CoupledDDPopulationDiagnostics.cpp
    src/equation/CoupledDDTransport.cpp
    src/equation/SplitDDRuntime.cpp
    src/numerics/ResidualNorm.cpp
    src/numerics/LineSearch.cpp
    src/numerics/BankRose.cpp
    src/simulation/PoissonSimulation.cpp
    src/simulation/ConfigParsing.cpp
    src/simulation/CurveSweep.cpp
    src/simulation/BoundaryControl.cpp
    src/simulation/ElectrothermalSimulation.cpp
    src/simulation/ElectrothermalSweep.cpp
    src/simulation/DCSweep.cpp
    src/simulation/CoupledLoadLine.cpp
    src/simulation/LoadLinePrediction.cpp
    src/simulation/LoadLineLinearSystem.cpp
    src/simulation/DCSweepPointSolver.cpp
    src/simulation/DCSweepState.cpp
    src/simulation/DCSweepConfigParsing.cpp
    src/simulation/DCSweepDiagnostics.cpp
    src/simulation/DCSweepStepControl.cpp
    src/simulation/ExtendedBorderedLoadLine.cpp
)

# The Python archive ships the same capability table as the native reader.
set(_regional_rules "${CMAKE_CURRENT_SOURCE_DIR}/configs/schema/regional-physics.json")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_regional_rules}")
file(READ "${_regional_rules}" VELA_REGIONAL_RULES)
configure_file(cmake/RegionalPhysicsRules.h.in generated/RegionalPhysicsRules.h @ONLY)
set_property(SOURCE src/solver/NewtonConfig.cpp APPEND PROPERTY
    INCLUDE_DIRECTORIES "${CMAKE_CURRENT_BINARY_DIR}/generated")

target_include_directories(vela_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

target_link_libraries(vela_core
    PUBLIC
        Eigen3::Eigen
        nlohmann_json::nlohmann_json
        spdlog::spdlog
        Boost::headers
)
target_compile_definitions(vela_core PUBLIC VELA_VERSION="${PROJECT_VERSION}")
if(VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12")
    target_compile_definitions(vela_core PUBLIC VELA_CONSTANTS_SENT_U2022_12=1)
    set(VELA_DEFAULT_MATERIALS_NAME default_materials_sentaurus_u2022_12.json)
else()
    set(VELA_DEFAULT_MATERIALS_NAME default_materials.json)
endif()
if(VELA_ENABLE_HDF5_STATE)
    if(NOT VELA_HDF5_TARGET)
        message(FATAL_ERROR "HDF5 state archives require a detected HDF5 library")
    endif()
    set(HIGHFIVE_FIND_HDF5 OFF)
    find_package(HighFive 3 CONFIG QUIET)
    if(NOT TARGET HighFive::Include)
        include(FetchContent)
        set(HIGHFIVE_UNIT_TESTS OFF CACHE BOOL "" FORCE)
        set(HIGHFIVE_EXAMPLES OFF CACHE BOOL "" FORCE)
        set(HIGHFIVE_BUILD_DOCS OFF CACHE BOOL "" FORCE)
        # HighFive v3.3.0; pin the source, rather than a moving branch.
        FetchContent_Declare(HighFive
            GIT_REPOSITORY https://github.com/highfive-devs/highfive.git
            GIT_TAG be0ddb3d43ce0f53db2d8b1438e819c5a5cb278a)
        FetchContent_MakeAvailable(HighFive)
    endif()
    target_sources(vela_core PRIVATE src/io/StateArchive.cpp src/io/DDSolutionState.cpp src/io/StateIdentity.cpp src/io/ElectrothermalState.cpp)
    target_link_libraries(vela_core PRIVATE HighFive::Include ${VELA_HDF5_TARGET})
    target_compile_definitions(vela_core PUBLIC VELA_ENABLE_HDF5_STATE=1)
    message(STATUS "Independent HDF5/HighFive state archive enabled; no FlatBuffers dependency")
endif()
option(VELA_ENABLE_OPENBLAS_THREAD_CONTROL "Enable explicit 1/2/4-thread OpenBLAS experiments" OFF)
if(VELA_ENABLE_OPENBLAS_THREAD_CONTROL)
    find_library(VELA_OPENBLAS_CONTROL_LIBRARY NAMES openblas REQUIRED)
    target_link_libraries(vela_core PUBLIC ${VELA_OPENBLAS_CONTROL_LIBRARY})
    set_property(SOURCE src/solver/LinearSolver.cpp APPEND PROPERTY
        COMPILE_DEFINITIONS VELA_HAS_OPENBLAS_THREAD_CONTROL=1)
endif()
target_sources(vela_core PRIVATE src/solver/MetisBackend.cpp)
target_sources(vela_core PRIVATE src/solver/LinearCapture.cpp)
target_sources(vela_core PRIVATE src/solver/MumpsBackend.cpp)
target_sources(vela_core PRIVATE src/solver/SuperLuMtBackend.cpp)
target_sources(vela_core PRIVATE src/solver/StrumpackBackend.cpp)
if(VELA_ENABLE_MKL_PARDISO)
    if(NOT WIN32 AND NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
        message(FATAL_ERROR "VELA_ENABLE_MKL_PARDISO requires Windows or Linux")
    endif()
    target_sources(vela_core PRIVATE src/solver/MklPardisoBackend.cpp)
    target_link_libraries(vela_core PRIVATE ${CMAKE_DL_LIBS})
    # Keep optional-backend compile flags out of the physics translation units.
    set_property(SOURCE src/solver/LinearSolver.cpp APPEND PROPERTY
        COMPILE_DEFINITIONS VELA_HAS_MKL_PARDISO=1)
    message(STATUS "oneMKL PARDISO runtime backend enabled (explicit runtime path required)")
else()
    message(STATUS "oneMKL PARDISO runtime backend disabled")
endif()
if(VELA_ENABLE_STRUMPACK AND TARGET STRUMPACK::strumpack)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    find_library(VELA_BACKEND_BLAS NAMES openblas REQUIRED)
    # Do not propagate the vendor target's OpenMP compile flags into physics.
    target_link_libraries(vela_core PUBLIC $<TARGET_LINKER_FILE:STRUMPACK::strumpack> ${VELA_BACKEND_BLAS} ${OpenMP_CXX_LIBRARIES})
    set_source_files_properties(src/solver/StrumpackBackend.cpp PROPERTIES COMPILE_DEFINITIONS VELA_HAS_STRUMPACK=1 COMPILE_OPTIONS "${OpenMP_CXX_FLAGS}")
    set_property(SOURCE src/solver/LinearSolver.cpp APPEND PROPERTY COMPILE_DEFINITIONS VELA_HAS_STRUMPACK=1)
    if(NOT MINGW)
        get_target_property(_strumpack_includes STRUMPACK::strumpack INTERFACE_INCLUDE_DIRECTORIES)
        set_property(SOURCE src/solver/StrumpackBackend.cpp PROPERTY INCLUDE_DIRECTORIES "${_strumpack_includes}")
    endif()
    message(STATUS "STRUMPACK uncompressed direct solver enabled")
    if(MINGW)
        configure_file("${VELA_MINGW_RUNTIME_DIR}/libstrumpack.dll" "${CMAKE_CURRENT_BINARY_DIR}/libstrumpack.dll" COPYONLY)
    endif()
endif()
if(VELA_ENABLE_SUPERLU_MT AND VELA_SUPERLU_MT_INCLUDE AND VELA_SUPERLU_MT_LIBRARY)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    target_link_libraries(vela_core PUBLIC ${VELA_SUPERLU_MT_LIBRARY} ${OpenMP_CXX_LIBRARIES})
    set_source_files_properties(src/solver/SuperLuMtBackend.cpp PROPERTIES COMPILE_DEFINITIONS VELA_HAS_SUPERLU_MT=1 COMPILE_OPTIONS "${OpenMP_CXX_FLAGS}")
    set_property(SOURCE src/solver/LinearSolver.cpp APPEND PROPERTY COMPILE_DEFINITIONS VELA_HAS_SUPERLU_MT=1)
    if(NOT MINGW)
        set_property(SOURCE src/solver/SuperLuMtBackend.cpp PROPERTY INCLUDE_DIRECTORIES "${VELA_SUPERLU_MT_INCLUDE}")
    endif()
    message(STATUS "SuperLU_MT OpenMP direct solver enabled")
    if(MINGW)
        configure_file("${VELA_MINGW_RUNTIME_DIR}/libsuperlu_mt_OPENMP.dll" "${CMAKE_CURRENT_BINARY_DIR}/libsuperlu_mt_OPENMP.dll" COPYONLY)
    endif()
endif()
if(TARGET PkgConfig::VELA_MUMPS)
    set_property(SOURCE src/solver/LinearSolver.cpp APPEND PROPERTY COMPILE_DEFINITIONS VELA_HAS_MUMPS=1)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    # Link only the runtime; OpenMP compilation is restricted to the adapters.
    # Propagating -fopenmp into physics/Eigen would change the control build.
    target_link_libraries(vela_core PUBLIC ${VELA_MUMPS_LINK_LIBRARIES} ${OpenMP_CXX_LIBRARIES})
    set_source_files_properties(src/solver/MumpsBackend.cpp PROPERTIES
        COMPILE_DEFINITIONS VELA_HAS_MUMPS=1
        COMPILE_OPTIONS "${OpenMP_CXX_FLAGS}")
    if(NOT MINGW)
        set_property(SOURCE src/solver/MumpsBackend.cpp PROPERTY INCLUDE_DIRECTORIES "${VELA_MUMPS_INCLUDE_DIRS}")
    endif()
    message(STATUS "MUMPS OpenMP direct solver enabled")
    if(MINGW)
        foreach(dll libmumps-dto.dll libesmumps.dll libscotch.dll libscotcherr.dll libmetis.dll libopenblas.dll libgomp-1.dll libgfortran-5.dll libquadmath-0.dll libbz2-1.dll liblzma-5.dll zlib1.dll libz-1.dll)
            if(EXISTS "${VELA_MINGW_RUNTIME_DIR}/${dll}")
                configure_file("${VELA_MINGW_RUNTIME_DIR}/${dll}" "${CMAKE_CURRENT_BINARY_DIR}/${dll}" COPYONLY)
            endif()
        endforeach()
    endif()
endif()
if(VELA_ENABLE_METIS AND VELA_METIS_TARGET)
    target_link_libraries(vela_core PUBLIC ${VELA_METIS_TARGET})
    target_compile_definitions(vela_core PUBLIC VELA_HAS_METIS=1)
    message(STATUS "METIS ordering enabled")
    if(MINGW)
        configure_file("${VELA_MINGW_RUNTIME_DIR}/libmetis.dll" "${CMAKE_CURRENT_BINARY_DIR}/libmetis.dll" COPYONLY)
    endif()
endif()
if(TARGET PkgConfig::UMFPACK)
    target_link_libraries(vela_core PUBLIC PkgConfig::UMFPACK)
    target_compile_definitions(vela_core PUBLIC VELA_HAS_UMFPACK=1)
endif()
if(TARGET PkgConfig::SPQR AND TARGET PkgConfig::CHOLMOD)
    target_link_libraries(vela_core PUBLIC PkgConfig::SPQR PkgConfig::CHOLMOD)
    target_compile_definitions(vela_core PUBLIC VELA_HAS_SPQR=1)
endif()

if(VELA_SPARSELU_ORDERING STREQUAL "AMD")
    target_compile_definitions(vela_core PUBLIC VELA_SPARSELU_ORDERING_AMD=1)
elseif(NOT VELA_SPARSELU_ORDERING STREQUAL "COLAMD")
    message(FATAL_ERROR
        "VELA_SPARSELU_ORDERING must be COLAMD or AMD")
endif()
message(STATUS "Eigen SparseLU ordering: ${VELA_SPARSELU_ORDERING}")

# Residual replay observes rounded operands, and paired fluxes and
# scalar/AD evaluations share their rounding order across translation units.
# Keep that order on FMA-capable targets, including for inline kernels in
# consumers. Explicit std::fma calls still perform fused operations.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(vela_core PUBLIC -ffp-contract=off)
endif()

if(MSVC)
    set_property(SOURCE src/solver/EftLinearDefect.cpp APPEND PROPERTY COMPILE_OPTIONS /fp:strict)
    set_property(SOURCE src/solver/EftLinearDefect.cpp APPEND PROPERTY COMPILE_DEFINITIONS VELA_STRICT_EFT_FP=1)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_property(SOURCE src/solver/EftLinearDefect.cpp APPEND PROPERTY COMPILE_OPTIONS -ffp-contract=off -fno-fast-math)
    set_property(SOURCE src/solver/EftLinearDefect.cpp APPEND PROPERTY COMPILE_DEFINITIONS VELA_STRICT_EFT_FP=1)
endif()

if(VELA_ENABLE_GPROF)
    target_compile_options(vela_core PUBLIC
        -pg
        -fno-omit-frame-pointer)
    target_link_options(vela_core INTERFACE -pg)
    if(MINGW)
        # MinGW gmon.out stores runtime virtual addresses. GNU gprof reads the
        # PE image's preferred addresses, so ASLR would make every sample and
        # call arc miss the executable symbol table.
        target_link_options(vela_core INTERFACE -Wl,--disable-dynamicbase)
    endif()
    message(STATUS "GNU gprof instrumentation enabled for Vela targets")
endif()

if(VELA_ENABLE_LTO)
    # MinGW GCC 16 expands CMake IPO to -flto=auto, whose parallel LTRANS
    # workers fail in the supported UCRT64 environment. A single LTRANS worker
    # is deterministic, preserves the measured Newton trajectory, and still
    # enables whole-program optimization.
    target_compile_options(vela_core PUBLIC -flto=1)
    target_link_options(vela_core INTERFACE -flto=1)
    message(STATUS "GNU single-worker link-time optimization enabled")
endif()

if(VELA_HDF5_TARGET AND VELA_ENABLE_HDF5)
    add_library(vela_sentaurus STATIC
        src/io/SentaurusTdrReader.cpp
        src/io/SentaurusTdrWriter.cpp
    )
    target_include_directories(vela_sentaurus PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    )
    target_compile_definitions(vela_sentaurus PUBLIC VELA_ENABLE_HDF5=1)
    target_link_libraries(vela_sentaurus PUBLIC
        nlohmann_json::nlohmann_json
        ${VELA_HDF5_TARGET}
    )
    find_package(zstd CONFIG QUIET)
    if(TARGET zstd::libzstd_static OR TARGET zstd::libzstd_shared)
        if(TARGET zstd::libzstd_static)
            target_link_libraries(vela_sentaurus PRIVATE zstd::libzstd_static)
        else()
            target_link_libraries(vela_sentaurus PRIVATE zstd::libzstd_shared)
        endif()
        target_sources(vela_sentaurus PRIVATE
            src/io/SentaurusOgawaReader.cpp
            src/io/SentaurusOgawaWriter.cpp
        )
        target_compile_definitions(vela_sentaurus PUBLIC VELA_ENABLE_OGAWA_TDR=1)
        set(VELA_HAS_OGAWA_TDR ON)
        message(STATUS "Sentaurus Ogawa TDR import enabled")
    else()
        message(STATUS "Sentaurus Ogawa TDR import disabled (Zstandard development package not found)")
    endif()
endif()

# ---------------------------------------------------------------------------
# Python API
# ---------------------------------------------------------------------------
if(VELA_ENABLE_PYTHON)
    set_target_properties(vela_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
    find_package(Python3 REQUIRED COMPONENTS Interpreter Development.Module)
    find_package(pybind11 CONFIG REQUIRED)

    pybind11_add_module(_core bindings/pyvela.cpp)
    target_link_libraries(_core PRIVATE vela_core)

    set(VELA_PYTHON_ROOT ${CMAKE_CURRENT_BINARY_DIR}/python)
    set(VELA_PYTHON_PACKAGE_DIR ${VELA_PYTHON_ROOT}/$<CONFIG>/vela)
    set_target_properties(_core PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${VELA_PYTHON_PACKAGE_DIR}"
        RUNTIME_OUTPUT_DIRECTORY "${VELA_PYTHON_PACKAGE_DIR}"
    )

    add_custom_command(TARGET _core POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
                ${CMAKE_CURRENT_SOURCE_DIR}/python/vela/__init__.py
                $<TARGET_FILE_DIR:_core>/__init__.py
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
                ${CMAKE_CURRENT_SOURCE_DIR}/python/vela/curves.py
                $<TARGET_FILE_DIR:_core>/curves.py
        VERBATIM)

        add_custom_target(vela_python_package_files ALL
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${CMAKE_CURRENT_SOURCE_DIR}/python/vela/__init__.py
            $<TARGET_FILE_DIR:_core>/__init__.py
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${CMAKE_CURRENT_SOURCE_DIR}/python/vela/curves.py
            $<TARGET_FILE_DIR:_core>/curves.py
        DEPENDS _core
        VERBATIM)

    add_test(NAME python_api
        COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_python_api.py)
    if(WIN32)
        set(_vela_python_api_path "D:\\msys64\\ucrt64\\bin;D:\\msys64\\usr\\bin;$ENV{PATH}")
        string(REPLACE ";" "\\;" _vela_python_api_path "${_vela_python_api_path}")
        set_tests_properties(python_api PROPERTIES
            ENVIRONMENT "PYTHONPATH=${VELA_PYTHON_ROOT}/$<CONFIG>;VELA_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR};PATH=${_vela_python_api_path}")
    else()
        set_tests_properties(python_api PROPERTIES
            ENVIRONMENT "PYTHONPATH=${VELA_PYTHON_ROOT}/$<CONFIG>;VELA_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}")
    endif()
endif()

# ---------------------------------------------------------------------------
# Example runner
# ---------------------------------------------------------------------------
add_executable(vela_example_runner src/tools/vela_example_runner.cpp)
target_link_libraries(vela_example_runner PRIVATE vela_core)
if(MINGW AND VELA_ENABLE_HDF5_STATE AND TARGET hdf5-shared)
    # The concurrency regression starts the launcher with a system-only PATH.
    # Use the linked HDF5 version and stage the UCRT64 compression dependencies.
    add_custom_command(TARGET vela_example_runner POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "$<TARGET_FILE:hdf5-shared>" "$<TARGET_FILE_DIR:vela_example_runner>"
        VERBATIM)
    foreach(dll IN ITEMS libsz-2.dll libaec-0.dll libz-ng2.dll zlib1.dll)
        if(EXISTS "${VELA_MINGW_RUNTIME_DIR}/${dll}")
            configure_file("${VELA_MINGW_RUNTIME_DIR}/${dll}" "${CMAKE_CURRENT_BINARY_DIR}/${dll}" COPYONLY)
        endif()
    endforeach()
endif()

# Each runner links a single arithmetic implementation. Keep both core builds
# on the same dependency, compiler-option and source configuration.
option(VELA_ENABLE_EXTENDED80_LINEAR "Enable extended80 SparseLU panels and exact EFT reuse" ON)
option(VELA_ENABLE_SLOT_BVDS_P0 "Enable the extended80 SLOT BVDS performance candidate" OFF)
include(CheckCXXSourceCompiles)
check_cxx_source_compiles([=[
    #include <limits>
    static_assert(std::numeric_limits<long double>::radix == 2);
    static_assert(std::numeric_limits<long double>::digits == 64);
    static_assert(std::numeric_limits<long double>::max_exponent == 16384);
    int main() {}
]=] VELA_HAS_EXTENDED80)
if(VELA_HAS_EXTENDED80)
    add_library(vela_core_extended80 STATIC)
    foreach(_property IN ITEMS SOURCES INCLUDE_DIRECTORIES INTERFACE_INCLUDE_DIRECTORIES
            COMPILE_DEFINITIONS INTERFACE_COMPILE_DEFINITIONS COMPILE_OPTIONS
            INTERFACE_COMPILE_OPTIONS LINK_LIBRARIES INTERFACE_LINK_LIBRARIES INTERFACE_LINK_OPTIONS)
        get_property(_value TARGET vela_core PROPERTY ${_property})
        set_property(TARGET vela_core_extended80 PROPERTY ${_property} "${_value}")
    endforeach()
    target_sources(vela_core_extended80 PRIVATE
        src/solver/ExtendedBoltzmannColdStart.cpp
        src/solver/ExtendedFixedBiasNewton.cpp
        src/equation/ExtendedMetalConductivity.cpp
        src/equation/ExtendedMetalDevice.cpp
        src/equation/ExtendedAveragePoissonGeometry.cpp
        src/equation/ExtendedPopulationDevice.cpp
    src/equation/ExtendedPhuMobPopulation.cpp)
    target_compile_definitions(vela_core_extended80 PUBLIC VELA_ARITHMETIC_EXTENDED80=1)
    if(VELA_ENABLE_SLOT_BVDS_P0)
        target_compile_definitions(vela_core_extended80 PUBLIC VELA_SLOT_BVDS_P0=1)
    endif()
    if(VELA_ENABLE_EXTENDED80_LINEAR)
        target_compile_definitions(vela_core_extended80 PUBLIC VELA_EXTENDED80_LINEAR=1)
    endif()
    if(VELA_ENABLE_EXTENDED80_LINEAR OR VELA_ENABLE_SLOT_BVDS_P0)
        include(cmake/Extended80Panels.cmake)
        vela_extended80_panels(vela_core_extended80)
    endif()
    add_executable(vela_example_runner_extended80 src/tools/vela_example_runner.cpp)
    target_link_libraries(vela_example_runner_extended80 PRIVATE vela_core_extended80)
    add_dependencies(vela_example_runner vela_example_runner_extended80)
endif()

# Independent validation entry; experiment controls are not simulation-schema options.
add_executable(vela_bvmethods_experiment src/tools/vela_bvmethods_experiment.cpp)
add_executable(vela_tri3_box_audit EXCLUDE_FROM_ALL src/tools/vela_tri3_box_audit.cpp)
target_link_libraries(vela_tri3_box_audit PRIVATE vela_core)
target_link_libraries(vela_bvmethods_experiment PRIVATE vela_core)

# Explicit diagnostic build; not installed or included in normal builds.
add_executable(vela_bvmethods_profile_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_profile_probe.cpp)
target_link_libraries(vela_bvmethods_profile_probe PRIVATE vela_core)

add_executable(vela_bvmethods_full_sweep_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_full_sweep_probe.cpp)
target_link_libraries(vela_bvmethods_full_sweep_probe PRIVATE vela_core)

add_executable(vela_bvmethods_qf_direction_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_qf_direction_probe.cpp)
target_link_libraries(vela_bvmethods_qf_direction_probe PRIVATE vela_core)

add_executable(vela_bvmethods_population_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_population_probe.cpp)
target_link_libraries(vela_bvmethods_population_probe PRIVATE vela_core)

add_executable(vela_bvmethods_weak_row_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_weak_row_probe.cpp)
target_link_libraries(vela_bvmethods_weak_row_probe PRIVATE vela_core)

add_executable(vela_bvmethods_population_jv_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_population_jv_probe.cpp)
target_link_libraries(vela_bvmethods_population_jv_probe PRIVATE vela_core)

add_executable(vela_bvmethods_linearization_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_linearization_probe.cpp)
target_link_libraries(vela_bvmethods_linearization_probe PRIVATE vela_core)

add_executable(vela_bvmethods_population_newton_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_population_newton_probe.cpp)
target_link_libraries(vela_bvmethods_population_newton_probe PRIVATE vela_core)

add_executable(vela_bvmethods_adaptive_bv_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_adaptive_bv_probe.cpp)
target_link_libraries(vela_bvmethods_adaptive_bv_probe PRIVATE vela_core)

add_executable(vela_bvmethods_restoration_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_restoration_probe.cpp)
target_link_libraries(vela_bvmethods_restoration_probe PRIVATE vela_core)

add_executable(vela_bvmethods_switch_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_switch_probe.cpp)
target_link_libraries(vela_bvmethods_switch_probe PRIVATE vela_core)

add_executable(vela_bvmethods_backend_comparison_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/bvmethods_backend_comparison_probe.cpp)
target_link_libraries(vela_bvmethods_backend_comparison_probe PRIVATE vela_core)

add_executable(vela_population_operator_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/population_operator_probe.cpp)
target_link_libraries(vela_population_operator_probe PRIVATE vela_core)

add_executable(vela_frozen_population_probe EXCLUDE_FROM_ALL
    scripts/diagnostics/frozen_population_probe.cpp)
target_link_libraries(vela_frozen_population_probe PRIVATE vela_core)

# ---------------------------------------------------------------------------
# Native launcher `vela device ...` (sdevice front end, contract C9)
# ---------------------------------------------------------------------------
# Configure-time snapshot; reconfigure to refresh after new commits.
set(VELA_GIT_DESCRIBE "unknown")
find_package(Git QUIET)
if(VELA_SOURCE_REVISION)
    set(VELA_GIT_DESCRIBE "${VELA_SOURCE_REVISION}")
elseif(Git_FOUND)
    execute_process(
        COMMAND ${GIT_EXECUTABLE} -C ${CMAKE_CURRENT_SOURCE_DIR}
                describe --tags --always --dirty
        RESULT_VARIABLE _vela_git_describe_result
        OUTPUT_VARIABLE _vela_git_describe
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET)
    if(_vela_git_describe_result EQUAL 0 AND NOT _vela_git_describe STREQUAL "")
        set(VELA_GIT_DESCRIBE "${_vela_git_describe}")
    endif()
endif()
add_executable(vela src/tools/vela.cpp)
add_executable(sd-sim src/tools/vela.cpp)
target_compile_definitions(sd-sim PRIVATE VELA_DIRECT_DEVICE_CLI=1)
foreach(_launcher IN ITEMS vela sd-sim)
    add_dependencies(${_launcher} vela_sdevice_pyz)
    target_compile_definitions(${_launcher} PRIVATE
        VELA_VERSION="${PROJECT_VERSION}"
        VELA_GIT_DESCRIBE="${VELA_GIT_DESCRIBE}")
    if(MINGW)
        # wmain entry point; fully static so the launcher also runs from the
        # package root, where the UCRT64 runtime DLLs (kept in bin/) are absent.
        target_link_options(${_launcher} PRIVATE -municode -static)
    elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_link_options(${_launcher} PRIVATE -static-libgcc -static-libstdc++)
    endif()
endforeach()

add_executable(pn2d_jacobian_block_audit src/tools/pn2d_jacobian_block_audit.cpp)
target_link_libraries(pn2d_jacobian_block_audit PRIVATE vela_core)

add_executable(alpha_from_sentaurus_f src/tools/alpha_from_sentaurus_f.cpp)
target_link_libraries(alpha_from_sentaurus_f PRIVATE vela_core)

add_executable(electrothermal_probe src/tools/electrothermal_probe.cpp)
target_link_libraries(electrothermal_probe PRIVATE vela_core)

add_executable(silicon_thermal_probe src/tools/silicon_thermal_probe.cpp)
target_link_libraries(silicon_thermal_probe PRIVATE vela_core)

add_executable(ialmob_probe src/tools/ialmob_probe.cpp)
target_link_libraries(ialmob_probe PRIVATE vela_core)
add_executable(ialmob_kernel_bench src/tools/ialmob_kernel_bench.cpp)
target_link_libraries(ialmob_kernel_bench PRIVATE vela_core)
add_executable(lattice_heat_probe src/tools/lattice_heat_probe.cpp)
target_link_libraries(lattice_heat_probe PRIVATE vela_core)
add_executable(ialmob_geometry_probe src/tools/ialmob_geometry_probe.cpp)
target_link_libraries(ialmob_geometry_probe PRIVATE vela_core)
add_executable(ialmob_element_probe src/tools/ialmob_element_probe.cpp)
target_link_libraries(ialmob_element_probe PRIVATE vela_core)
add_executable(ialmob_element_avalanche_probe src/tools/ialmob_element_avalanche_probe.cpp)
target_link_libraries(ialmob_element_avalanche_probe PRIVATE vela_core)

add_executable(sentaurus_vanoverstraeten_fit src/tools/sentaurus_vanoverstraeten_fit.cpp)
target_link_libraries(sentaurus_vanoverstraeten_fit PRIVATE vela_core)

add_executable(vanoverstraeten_parameter_sweep src/tools/vanoverstraeten_parameter_sweep.cpp)
target_link_libraries(vanoverstraeten_parameter_sweep PRIVATE vela_core)

if(VELA_HDF5_TARGET AND VELA_ENABLE_HDF5)
    add_executable(sentaurus_import src/tools/sentaurus_import.cpp)
    target_link_libraries(sentaurus_import PRIVATE vela_sentaurus)
    add_dependencies(sd-sim sentaurus_import)
endif()

# WP11: install only the frontend's runtime closure, never reference fixtures.
# Keep both the documented root launcher and the conventional bin/ entry point.
set(_vela_distribution_targets vela sd-sim vela_example_runner)
if(TARGET vela_example_runner_extended80)
    list(APPEND _vela_distribution_targets vela_example_runner_extended80)
endif()
if(TARGET sentaurus_import)
    list(APPEND _vela_distribution_targets sentaurus_import)
endif()
if(UNIX AND NOT APPLE)
    set_target_properties(${_vela_distribution_targets} PROPERTIES
        BUILD_RPATH_USE_ORIGIN TRUE
        INSTALL_RPATH_USE_LINK_PATH FALSE
        INSTALL_RPATH "$ORIGIN/../lib")
    # Each packaged ELF gets its own relative DT_RUNPATH. The packager also
    # normalizes copied third-party/Python libraries, whose tags CMake cannot set.
    foreach(_vela_target IN LISTS _vela_distribution_targets)
        target_link_options(${_vela_target} PRIVATE -Wl,--enable-new-dtags)
    endforeach()
endif()
install(TARGETS ${_vela_distribution_targets}
    RUNTIME_DEPENDENCY_SET vela_distribution_dependencies
    RUNTIME DESTINATION bin COMPONENT SDeviceRuntime)
install(PROGRAMS "$<TARGET_FILE:vela>" DESTINATION . COMPONENT SDeviceRuntime)
install(PROGRAMS "$<TARGET_FILE:sd-sim>" DESTINATION . COMPONENT SDeviceRuntime)
if(WIN32)
    install(RUNTIME_DEPENDENCY_SET vela_distribution_dependencies
        DIRECTORIES "${VELA_MINGW_RUNTIME_DIR}"
        PRE_EXCLUDE_REGEXES "api-ms-.*" "ext-ms-.*"
        POST_EXCLUDE_REGEXES ".*[Ww][Ii][Nn][Dd][Oo][Ww][Ss][/\\\\].*"
        RUNTIME DESTINATION bin COMPONENT SDeviceRuntime)
else()
    install(RUNTIME_DEPENDENCY_SET vela_distribution_dependencies
        PRE_EXCLUDE_REGEXES "^ld-linux.*" "^lib(c|m|pthread|dl|rt|resolv)\\.so.*"
        LIBRARY DESTINATION lib COMPONENT SDeviceRuntime)
endif()
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/bin/vela_sdevice.pyz"
    DESTINATION bin COMPONENT SDeviceRuntime)
install(FILES share/vela/materials/models.par share/vela/materials/default_materials.json
    share/vela/materials/gas.par
    DESTINATION share/vela/materials COMPONENT SDeviceRuntime)
install(DIRECTORY schemas/ configs/schema/
    DESTINATION share/vela/schemas COMPONENT SDeviceRuntime FILES_MATCHING PATTERN "*.json")
install(DIRECTORY configs/templates/
    DESTINATION share/vela/templates COMPONENT SDeviceRuntime FILES_MATCHING PATTERN "*.json")
install(FILES docs/sentaurus_sdevice_workflow.md docs/sdevice_packaging.md
    DESTINATION share/vela/docs COMPONENT SDeviceRuntime)
install(FILES LICENSE DESTINATION . COMPONENT SDeviceRuntime)

# Explicit Windows desktop distribution target, enabled by supplying the two
# packaging dependencies. The normal solver build does not use Nuitka or MKL.
set(VELA_SDS_NUITKA_PYTHON "" CACHE FILEPATH "Windows x64 CPython 3.12 with Nuitka and Matplotlib")
set(VELA_SDS_MKL_ROOT "" CACHE PATH "oneMKL 2026.1 installation for the Windows SDS package")
set(VELA_SDS_DEFAULT_RESULTS "" CACHE PATH "Grouped Workbench results to bundle with SDS")
if(VELA_SDS_NUITKA_PYTHON OR VELA_SDS_MKL_ROOT)
    if(NOT WIN32 OR NOT MINGW OR CMAKE_CONFIGURATION_TYPES
            OR NOT CMAKE_BUILD_TYPE STREQUAL "Release"
            OR NOT TARGET vela_example_runner_extended80 OR NOT TARGET sentaurus_import)
        message(FATAL_ERROR "SDS packaging requires the Windows UCRT64 Release build with HDF5 and extended80.")
    endif()
    if(NOT EXISTS "${VELA_SDS_NUITKA_PYTHON}" OR IS_DIRECTORY "${VELA_SDS_NUITKA_PYTHON}")
        message(FATAL_ERROR "Set VELA_SDS_NUITKA_PYTHON to a Windows x64 CPython 3.12 executable with Nuitka and Matplotlib.")
    endif()
    if(NOT EXISTS "${VELA_SDS_MKL_ROOT}/bin/mkl_rt.3.dll")
        message(FATAL_ERROR "Set VELA_SDS_MKL_ROOT to the Windows oneMKL 2026.1 installation directory.")
    endif()
    set(_vela_sds_results_args)
    if(VELA_SDS_DEFAULT_RESULTS)
        list(APPEND _vela_sds_results_args --default-results "${VELA_SDS_DEFAULT_RESULTS}")
    endif()
    add_custom_target(sds_package
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/scripts/package_vela_workbench.py"
                --build-dir "${CMAKE_CURRENT_BINARY_DIR}"
                --toolchain-bin "${VELA_MINGW_RUNTIME_DIR}"
                --mkl "${VELA_SDS_MKL_ROOT}"
                --nuitka-python "${VELA_SDS_NUITKA_PYTHON}"
                --output "${CMAKE_CURRENT_BINARY_DIR}/sds-package"
                ${_vela_sds_results_args}
                --replace-existing
        DEPENDS sd-sim vela vela_example_runner vela_example_runner_extended80 sentaurus_import
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        COMMENT "Building the SDS Windows x64 distribution"
        USES_TERMINAL VERBATIM)
endif()

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
enable_testing()
include(CTest)

set(VELA_ASCII_CHECK_SCRIPT ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CheckAscii.cmake)

function(vela_windows_msys2_test_env out_var)
    if(WIN32)
        set(_vela_test_path "D:\\msys64\\ucrt64\\bin;D:\\msys64\\usr\\bin;$ENV{PATH}")
        string(REPLACE ";" "\\;" _vela_test_path "${_vela_test_path}")
        set(${out_var} "PATH=${_vela_test_path}" PARENT_SCOPE)
    else()
        set(${out_var} "" PARENT_SCOPE)
    endif()
endfunction()

function(vela_set_windows_msys2_test_path test_name)
    if(WIN32)
        vela_windows_msys2_test_env(_vela_env)
        set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "${_vela_env}")
    endif()
endfunction()

add_custom_target(check_ascii
    COMMAND ${CMAKE_COMMAND}
            -DVELA_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
            -P ${VELA_ASCII_CHECK_SCRIPT}
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Checking tests/src/include for non-ASCII bytes"
    VERBATIM)

add_test(NAME bvmethods_or_full_qualification
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_bvmethods_or_full.py)
set_tests_properties(bvmethods_or_full_qualification PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

add_test(NAME bvmethods_stopping_counterfactual
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_bvmethods_stopping_counterfactual.py)
set_tests_properties(bvmethods_stopping_counterfactual PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

add_test(NAME bvmethods_full_ablation_qualification
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_bvmethods_full_ablation.py)
set_tests_properties(bvmethods_full_ablation_qualification PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

add_test(NAME ascii_sources
    COMMAND ${CMAKE_COMMAND}
            -DVELA_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
            -P ${VELA_ASCII_CHECK_SCRIPT})

add_executable(test_scaling tests/test_scaling.cpp tests/test_physical_constants.cpp)
if(VELA_ENABLE_HDF5_STATE)
    add_executable(test_state_archive tests/test_state_archive.cpp)
    target_link_libraries(test_state_archive PRIVATE vela_core Catch2::Catch2WithMain)
    add_test(NAME state_archive_contract COMMAND test_state_archive)
    vela_set_windows_msys2_test_path(state_archive_contract)
    add_executable(vela_state_archive_tool src/tools/vela_state_archive_tool.cpp)
    target_link_libraries(vela_state_archive_tool PRIVATE vela_core)
    add_test(NAME state_archive_python_interop
        COMMAND ${CMAKE_COMMAND} -E env "VELA_STATE_ARCHIVE_TOOL=$<TARGET_FILE:vela_state_archive_tool>"
            ${Python3_EXECUTABLE} -m unittest tests.regression.test_state_archive)
    set_tests_properties(state_archive_python_interop PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    vela_set_windows_msys2_test_path(state_archive_python_interop)
    add_test(NAME state_archive_dc_worker
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_hdf5_state_worker.py
            --runner $<TARGET_FILE:vela_example_runner>)
    set_tests_properties(state_archive_dc_worker PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    vela_set_windows_msys2_test_path(state_archive_dc_worker)
endif()
target_link_libraries(test_scaling PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_mesh tests/test_mesh.cpp)
target_link_libraries(test_mesh PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_builtin_material_alignment tests/test_builtin_material_alignment.cpp)
target_link_libraries(test_builtin_material_alignment PRIVATE vela_core Catch2::Catch2WithMain)
target_compile_definitions(test_builtin_material_alignment PRIVATE
    VELA_DEFAULT_MATERIALS_FILE="${CMAKE_CURRENT_SOURCE_DIR}/share/vela/materials/${VELA_DEFAULT_MATERIALS_NAME}"
    VELA_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_executable(test_poisson tests/test_poisson.cpp)
target_link_libraries(test_poisson PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_linear_solver tests/test_linear_solver.cpp)
target_link_libraries(test_linear_solver PRIVATE vela_core Catch2::Catch2WithMain)
add_executable(test_mkl_pardiso tests/test_mkl_pardiso.cpp)
target_link_libraries(test_mkl_pardiso PRIVATE vela_core Catch2::Catch2WithMain)
if(VELA_ENABLE_MKL_PARDISO)
    # A deterministic vendor-error fixture; never linked into vela_core.
    add_library(mkl_pardiso_test_runtime SHARED tests/fixtures/mkl_pardiso_test_runtime.cpp)
    add_library(mkl_pardiso_no_symbols SHARED tests/fixtures/mkl_pardiso_no_symbols.cpp)
    add_dependencies(test_mkl_pardiso mkl_pardiso_test_runtime mkl_pardiso_no_symbols)
    target_compile_definitions(test_mkl_pardiso PRIVATE
        VELA_HAS_MKL_PARDISO=1
        VELA_TEST_MKL_LIBRARY="$<TARGET_FILE:mkl_pardiso_test_runtime>"
        VELA_TEST_MKL_NO_SYMBOLS="$<TARGET_FILE:mkl_pardiso_no_symbols>")
endif()
if(VELA_ENABLE_OPENBLAS_THREAD_CONTROL)
    target_compile_definitions(test_linear_solver PRIVATE VELA_HAS_OPENBLAS_THREAD_CONTROL=1)
endif()
if(VELA_ENABLE_STRUMPACK AND TARGET STRUMPACK::strumpack)
    target_compile_definitions(test_linear_solver PRIVATE VELA_HAS_STRUMPACK=1)
endif()
if(VELA_ENABLE_SUPERLU_MT AND VELA_SUPERLU_MT_INCLUDE AND VELA_SUPERLU_MT_LIBRARY)
    target_compile_definitions(test_linear_solver PRIVATE VELA_HAS_SUPERLU_MT=1)
endif()
if(TARGET PkgConfig::VELA_MUMPS)
    target_compile_definitions(test_linear_solver PRIVATE VELA_HAS_MUMPS=1)
endif()

# Diagnostic replay of frozen Newton systems through the shared linear backend.
add_executable(vela_physics_frozen_audit EXCLUDE_FROM_ALL scripts/diagnostics/physics_frozen_audit.cpp)
target_link_libraries(vela_physics_frozen_audit PRIVATE vela_core)

add_executable(vela_coupled_frozen_replay EXCLUDE_FROM_ALL scripts/diagnostics/coupled_frozen_replay.cpp)
target_link_libraries(vela_coupled_frozen_replay PRIVATE vela_core)

add_executable(linear_solver_replay EXCLUDE_FROM_ALL src/tools/linear_solver_replay.cpp)
target_link_libraries(linear_solver_replay PRIVATE vela_core)
add_executable(linear_solver_strategy_study EXCLUDE_FROM_ALL src/tools/linear_solver_strategy_study.cpp)
target_link_libraries(linear_solver_strategy_study PRIVATE vela_core)

# Separate executables prevent EIGEN_USE_BLAS from changing production physics
# or mixing incompatible Eigen template instantiations with vela_core.
if(TARGET PkgConfig::UMFPACK AND VELA_ENABLE_STRUMPACK AND TARGET STRUMPACK::strumpack)
    foreach(study linear_solver_acceleration_study linear_solver_acceleration_blas_study)
        add_executable(${study} EXCLUDE_FROM_ALL src/tools/linear_solver_acceleration_study.cpp)
        target_include_directories(${study} PRIVATE include)
        target_compile_definitions(${study} PRIVATE EIGEN_DONT_PARALLELIZE)
        target_link_libraries(${study} PRIVATE Eigen3::Eigen nlohmann_json::nlohmann_json
            PkgConfig::UMFPACK STRUMPACK::strumpack ${VELA_BACKEND_BLAS})
        # MSYS2's root -isystem path interferes with GCC include_next.
        if(MINGW)
            set_property(TARGET ${study} PROPERTY NO_SYSTEM_FROM_IMPORTED ON)
        endif()
    endforeach()
    target_compile_definitions(linear_solver_acceleration_blas_study PRIVATE EIGEN_USE_BLAS)
endif()

add_executable(test_performance_profiler tests/test_performance_profiler.cpp)
target_link_libraries(test_performance_profiler PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_box_geometry tests/test_box_geometry.cpp)
target_link_libraries(test_box_geometry PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_csv_utils tests/test_csv_utils.cpp)
target_link_libraries(test_csv_utils PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_bernoulli tests/test_bernoulli.cpp)
target_link_libraries(test_bernoulli PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_production_numerics tests/test_production_numerics.cpp)
target_sources(test_production_numerics PRIVATE tests/test_shadow_convergence.cpp)
target_link_libraries(test_production_numerics PRIVATE vela_core Catch2::Catch2WithMain)
add_test(NAME shadow_convergence_replay
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_shadow_convergence_replay.py)
add_executable(test_split_dd_runtime tests/test_split_dd_runtime.cpp)
target_link_libraries(test_split_dd_runtime PRIVATE vela_core Catch2::Catch2WithMain)
add_executable(test_split_dd_state tests/test_split_dd_state.cpp)
target_link_libraries(test_split_dd_state PRIVATE vela_core Catch2::Catch2WithMain)
add_executable(test_permittivity_assembly tests/test_permittivity_assembly.cpp)
target_link_libraries(test_permittivity_assembly PRIVATE vela_core Catch2::Catch2WithMain)
add_executable(test_element_box_transport tests/test_element_box_transport.cpp)
target_sources(test_element_box_transport PRIVATE tests/test_dilute_fermi_transport.cpp)
target_link_libraries(test_element_box_transport PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_sg_flux tests/test_sg_flux.cpp)
target_link_libraries(test_sg_flux PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_carrier_statistics tests/test_carrier_statistics.cpp)
add_executable(test_legacy_population_runtime tests/test_legacy_population_runtime.cpp)
target_link_libraries(test_legacy_population_runtime PRIVATE vela_core Catch2::Catch2WithMain)
target_sources(test_carrier_statistics PRIVATE tests/test_slot_log_inverse.cpp)
target_sources(test_carrier_statistics PRIVATE tests/test_slot_population_coordinates.cpp)
target_link_libraries(test_carrier_statistics PRIVATE vela_core Catch2::Catch2WithMain)
add_executable(test_slot_population_hold tests/test_slot_population_hold.cpp)
target_link_libraries(test_slot_population_hold PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_joyce_dixon_contract tests/test_joyce_dixon_contract.cpp)
target_link_libraries(test_joyce_dixon_contract PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_bvmethods_av_contract tests/test_bvmethods_av_contract.cpp)
target_link_libraries(test_bvmethods_av_contract PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_bvmethods_population_newton tests/test_bvmethods_population_newton.cpp)
target_link_libraries(test_bvmethods_population_newton PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_bvmethods_derivative_switch tests/test_bvmethods_derivative_switch.cpp)
target_link_libraries(test_bvmethods_derivative_switch PRIVATE Catch2::Catch2WithMain)
target_include_directories(test_bvmethods_derivative_switch PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

add_executable(test_dd_gummel tests/test_dd_gummel.cpp)
target_link_libraries(test_dd_gummel PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_gummel_high_doping tests/test_gummel_high_doping.cpp)
target_link_libraries(test_gummel_high_doping PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_device_stability tests/test_device_stability.cpp)
target_link_libraries(test_device_stability PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_newton_solver tests/test_newton_solver.cpp)
target_link_libraries(test_newton_solver PRIVATE vela_core Catch2::Catch2WithMain)

option(VELA_ENABLE_JACOBIAN_DISPATCH_EXPERIMENT "Enable OpenMP and PSTL/TBB Jacobian dispatchers" OFF)
if(VELA_ENABLE_JACOBIAN_DISPATCH_EXPERIMENT)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    find_package(TBB CONFIG REQUIRED COMPONENTS tbb)
    add_library(vela_jacobian_dispatch STATIC src/equation/JacobianParallelDispatch.cpp)
    target_link_libraries(vela_jacobian_dispatch PRIVATE OpenMP::OpenMP_CXX TBB::tbb)
    target_link_libraries(vela_core PRIVATE vela_jacobian_dispatch)
    set_property(SOURCE src/equation/CoupledDDAssembler.cpp
                        src/equation/CoupledDDJacobian.cpp
                        src/equation/CoupledDDPopulationDiagnostics.cpp APPEND
        PROPERTY COMPILE_DEFINITIONS VELA_HAS_JACOBIAN_DISPATCH_EXPERIMENT=1)
    target_compile_definitions(test_newton_solver PRIVATE VELA_TEST_JACOBIAN_DISPATCH=1)
endif()
add_executable(test_newton_trend_stop tests/test_newton_trend_stop.cpp)
target_include_directories(test_newton_trend_stop PRIVATE include)
target_link_libraries(test_newton_trend_stop PRIVATE Catch2::Catch2WithMain)
add_test(NAME newton_trend_stop COMMAND test_newton_trend_stop)

add_executable(test_update_error_report tests/test_update_error_report.cpp)
target_link_libraries(test_update_error_report PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_external_state tests/test_external_state.cpp)
target_link_libraries(test_external_state PRIVATE vela_core Catch2::Catch2WithMain)
target_compile_definitions(test_external_state PRIVATE
    VELA_EXAMPLE_RUNNER_EXE="$<TARGET_FILE:vela_example_runner>")
add_dependencies(test_external_state vela_example_runner)

add_executable(test_mobility tests/test_mobility.cpp tests/test_ialmob.cpp tests/test_ialmob_temperature_hfs.cpp tests/test_silicon_thermal.cpp tests/test_ialmob_jacobian.cpp tests/test_ialmob_transport.cpp)
target_link_libraries(test_mobility PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_phumob tests/test_phumob.cpp)
target_link_libraries(test_phumob PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_impact_ionization tests/test_impact_ionization.cpp tests/test_ialmob_element_avalanche.cpp)
target_link_libraries(test_impact_ionization PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_path_ionization_integral tests/test_path_ionization_integral.cpp)
target_link_libraries(test_path_ionization_integral PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_cell_reconstructed_avalanche tests/test_cell_reconstructed_avalanche.cpp)
target_link_libraries(test_cell_reconstructed_avalanche PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_element_edge_gss_laux_avalanche tests/test_element_edge_gss_laux_avalanche.cpp)
target_link_libraries(test_element_edge_gss_laux_avalanche PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_fixed_state_operator_audit tests/test_fixed_state_operator_audit.cpp)
target_link_libraries(test_fixed_state_operator_audit PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_bv_process_probe tests/test_bv_process_probe.cpp)
target_link_libraries(test_bv_process_probe PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_recombination tests/test_recombination.cpp tests/test_region_physics.cpp)
target_link_libraries(test_recombination PRIVATE vela_core Catch2::Catch2WithMain)
add_executable(test_nonlocalpath_contract tests/test_nonlocalpath_contract.cpp)
target_link_libraries(test_nonlocalpath_contract PRIVATE vela_core Catch2::Catch2WithMain)
add_test(NAME nonlocalpath_n1_contract COMMAND test_nonlocalpath_contract)
vela_set_windows_msys2_test_path(nonlocalpath_n1_contract)
add_executable(test_nonlocalpath_geometry tests/test_nonlocalpath_geometry.cpp)
target_link_libraries(test_nonlocalpath_geometry PRIVATE vela_core Catch2::Catch2WithMain)
add_test(NAME nonlocalpath_n2_geometry COMMAND test_nonlocalpath_geometry)
vela_set_windows_msys2_test_path(nonlocalpath_n2_geometry)
add_executable(vela_nonlocalpath_geometry_probe EXCLUDE_FROM_ALL src/tools/vela_nonlocalpath_geometry_probe.cpp)
target_link_libraries(vela_nonlocalpath_geometry_probe PRIVATE vela_core)
add_executable(test_nonlocalpath_phonon tests/test_nonlocalpath_phonon.cpp)
target_link_libraries(test_nonlocalpath_phonon PRIVATE vela_core Catch2::Catch2WithMain)
add_test(NAME nonlocalpath_n3_phonon COMMAND test_nonlocalpath_phonon)
vela_set_windows_msys2_test_path(nonlocalpath_n3_phonon)

add_executable(test_nonlocalpath_source tests/test_nonlocalpath_source.cpp)
target_link_libraries(test_nonlocalpath_source PRIVATE vela_core Catch2::Catch2WithMain)
add_test(NAME nonlocalpath_n4_source COMMAND test_nonlocalpath_source)
vela_set_windows_msys2_test_path(nonlocalpath_n4_source)

add_executable(vela_nonlocalpath_source_probe EXCLUDE_FROM_ALL src/tools/vela_nonlocalpath_source_probe.cpp)
target_link_libraries(vela_nonlocalpath_source_probe PRIVATE vela_core)
add_executable(test_lattice_heat tests/test_lattice_heat.cpp)
target_link_libraries(test_lattice_heat PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_density_gradient_quantum_potential tests/test_density_gradient_quantum_potential.cpp)
target_link_libraries(test_density_gradient_quantum_potential PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_line_search_backtrack_failure tests/test_line_search_backtrack_failure.cpp)
target_link_libraries(test_line_search_backtrack_failure PRIVATE vela_core Catch2::Catch2WithMain)
add_executable(test_bank_rose tests/test_bank_rose.cpp)
target_link_libraries(test_bank_rose PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_dc_sweep tests/test_dc_sweep.cpp)
target_link_libraries(test_dc_sweep PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_dc_sweep_output_contract tests/test_dc_sweep_output_contract.cpp)
target_link_libraries(test_dc_sweep_output_contract PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_vtu_writer tests/test_vtu_writer.cpp)
target_link_libraries(test_vtu_writer PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_pseudo_arclength tests/test_pseudo_arclength.cpp)
target_link_libraries(test_pseudo_arclength PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_coupled_load_line
    tests/test_coupled_load_line.cpp
    tests/test_load_line_residual.cpp
    tests/test_primary_variable_coordinates.cpp)
target_link_libraries(test_coupled_load_line PRIVATE vela_core Catch2::Catch2WithMain)

# Header-only policy test: no solver rebuild or commercial inputs are needed.
add_executable(test_bvmethods_step_control tests/test_bvmethods_step_control.cpp)
target_include_directories(test_bvmethods_step_control PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(test_bvmethods_step_control PRIVATE Catch2::Catch2WithMain nlohmann_json::nlohmann_json)

add_executable(test_solution_validation tests/test_solution_validation.cpp)
add_executable(test_stored_charge tests/test_stored_charge.cpp)
target_link_libraries(test_stored_charge PRIVATE vela_core Catch2::Catch2WithMain)
target_link_libraries(test_solution_validation PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_electric_field_diagnostics tests/test_electric_field_diagnostics.cpp)
target_link_libraries(test_electric_field_diagnostics PRIVATE vela_core Catch2::Catch2WithMain)
target_compile_definitions(test_dc_sweep PRIVATE VELA_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

add_executable(test_boundary_conditions tests/test_boundary_conditions.cpp)
target_link_libraries(test_boundary_conditions PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_schottky_contact tests/test_schottky_contact.cpp)
target_link_libraries(test_schottky_contact PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_poisson_neumann tests/test_poisson_neumann.cpp)
target_link_libraries(test_poisson_neumann PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_mos_interface_charge tests/test_mos_interface_charge.cpp)
target_link_libraries(test_mos_interface_charge PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_poisson_charge_volume tests/test_poisson_charge_volume.cpp)
target_link_libraries(test_poisson_charge_volume PRIVATE vela_core Catch2::Catch2WithMain)

add_executable(test_material_local_poisson_charge tests/test_material_local_poisson_charge.cpp)
target_link_libraries(test_material_local_poisson_charge PRIVATE vela_core Catch2::Catch2WithMain)

if(VELA_HDF5_TARGET AND VELA_ENABLE_HDF5)
    add_executable(test_sentaurus_tdr_reader tests/test_sentaurus_tdr_reader.cpp)
    target_link_libraries(test_sentaurus_tdr_reader PRIVATE vela_sentaurus vela_core Catch2::Catch2WithMain)
endif()


include(Catch)

function(vela_catch_discover_tests target_name)
    if(WIN32)
        vela_windows_msys2_test_env(_vela_env)
        catch_discover_tests(${target_name} ${ARGN} PROPERTIES LABELS smoke ENVIRONMENT "${_vela_env}")
    else()
        catch_discover_tests(${target_name} ${ARGN} PROPERTIES LABELS smoke)
    endif()
endfunction()

vela_catch_discover_tests(test_scaling)
vela_catch_discover_tests(test_mesh)
vela_catch_discover_tests(test_builtin_material_alignment)
vela_catch_discover_tests(test_poisson)
add_test(NAME poisson COMMAND test_poisson [poisson])
vela_catch_discover_tests(test_linear_solver)
vela_catch_discover_tests(test_slot_population_hold)
# Preserve the caller's optional MKL loader PATH and Catch2's skip metadata.
# The Windows presets already supply the UCRT64 runtime PATH.
catch_discover_tests(test_mkl_pardiso PROPERTIES LABELS smoke)
vela_catch_discover_tests(test_performance_profiler)
vela_catch_discover_tests(test_box_geometry)
vela_catch_discover_tests(test_csv_utils)
vela_catch_discover_tests(test_bernoulli)
vela_catch_discover_tests(test_production_numerics)
vela_catch_discover_tests(test_split_dd_state)
vela_catch_discover_tests(test_split_dd_runtime)
vela_catch_discover_tests(test_permittivity_assembly)
vela_catch_discover_tests(test_element_box_transport)
vela_catch_discover_tests(test_sg_flux)
if(TARGET vela_core_extended80)
    add_executable(test_extended80_local_contract tests/test_extended80_local_contract.cpp)
    add_executable(test_extended80_region_physics tests/test_region_physics.cpp)
    target_link_libraries(test_extended80_region_physics PRIVATE vela_core_extended80 Catch2::Catch2WithMain)
    add_test(NAME extended80_region_physics COMMAND test_extended80_region_physics)
    vela_set_windows_msys2_test_path(extended80_region_physics)
    target_link_libraries(test_extended80_local_contract PRIVATE vela_core_extended80 Catch2::Catch2WithMain)
    vela_catch_discover_tests(test_extended80_local_contract)
endif()

vela_catch_discover_tests(test_joyce_dixon_contract)
vela_catch_discover_tests(test_legacy_population_runtime)
vela_catch_discover_tests(test_bvmethods_av_contract)
vela_catch_discover_tests(test_bvmethods_population_newton)
vela_catch_discover_tests(test_bvmethods_derivative_switch)
vela_catch_discover_tests(test_dd_gummel)
add_test(NAME dd COMMAND test_dd_gummel [gummel])
vela_catch_discover_tests(test_gummel_high_doping)
vela_catch_discover_tests(test_device_stability)
add_test(NAME device_stability COMMAND test_device_stability [device_stability])
vela_catch_discover_tests(test_newton_solver)
vela_catch_discover_tests(test_update_error_report)
vela_catch_discover_tests(test_external_state)
vela_catch_discover_tests(test_mobility)
vela_catch_discover_tests(test_phumob)
vela_catch_discover_tests(test_impact_ionization)
vela_catch_discover_tests(test_path_ionization_integral)
vela_catch_discover_tests(test_cell_reconstructed_avalanche)
vela_catch_discover_tests(test_element_edge_gss_laux_avalanche)
vela_catch_discover_tests(test_fixed_state_operator_audit)
vela_catch_discover_tests(test_bv_process_probe)
vela_catch_discover_tests(test_recombination)
vela_catch_discover_tests(test_lattice_heat)
vela_catch_discover_tests(test_density_gradient_quantum_potential)
vela_catch_discover_tests(test_line_search_backtrack_failure)
vela_catch_discover_tests(test_bank_rose)
vela_catch_discover_tests(test_dc_sweep)
add_test(NAME dc_sweep COMMAND test_dc_sweep [dc_sweep])
vela_catch_discover_tests(test_dc_sweep_output_contract)
add_test(NAME dc_sweep_output_contract COMMAND test_dc_sweep_output_contract [output_contract])
vela_catch_discover_tests(test_vtu_writer)
add_test(NAME vtu_writer COMMAND test_vtu_writer [vtu_writer])
vela_catch_discover_tests(test_pseudo_arclength)
add_test(NAME pseudo_arclength COMMAND test_pseudo_arclength [arclength])
vela_set_windows_msys2_test_path(pseudo_arclength)
vela_catch_discover_tests(test_coupled_load_line)
vela_catch_discover_tests(test_bvmethods_step_control)
add_test(NAME coupled_load_line COMMAND test_coupled_load_line [coupled_load_line])
vela_set_windows_msys2_test_path(coupled_load_line)
vela_catch_discover_tests(test_solution_validation)
vela_catch_discover_tests(test_stored_charge)
vela_catch_discover_tests(test_electric_field_diagnostics)
add_test(NAME electric_field_diagnostics COMMAND test_electric_field_diagnostics [electric_field])
vela_catch_discover_tests(test_boundary_conditions)
add_test(NAME boundary COMMAND test_boundary_conditions [boundary])
vela_catch_discover_tests(test_schottky_contact)
add_test(NAME schottky COMMAND test_schottky_contact [schottky])
vela_catch_discover_tests(test_poisson_neumann)
vela_catch_discover_tests(test_mos_interface_charge)
vela_catch_discover_tests(test_poisson_charge_volume)
add_test(NAME interface COMMAND test_mos_interface_charge [interface])
vela_catch_discover_tests(test_material_local_poisson_charge)

if(VELA_HDF5_TARGET AND VELA_ENABLE_HDF5)
    vela_catch_discover_tests(test_sentaurus_tdr_reader)
    add_test(NAME sentaurus_tdr COMMAND test_sentaurus_tdr_reader [sentaurus])
    vela_set_windows_msys2_test_path(sentaurus_tdr)
endif()

foreach(_vela_manual_cpp_test IN ITEMS
    poisson
    dd
    device_stability
    dc_sweep
    electric_field_diagnostics
    boundary
    schottky
    interface
)
    vela_set_windows_msys2_test_path(${_vela_manual_cpp_test})
endforeach()


add_test(NAME reference_tcad_regression
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_reference_tcad_tools.py)
vela_set_windows_msys2_test_path(reference_tcad_regression)
set_property(TEST reference_tcad_regression APPEND PROPERTY ENVIRONMENT
    "VELA_EXAMPLE_RUNNER=$<TARGET_FILE:vela_example_runner>")

add_test(NAME poisson_arithmetic_probe
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_poisson_arithmetic_probe.py
            --runner $<TARGET_FILE:vela_example_runner>)
vela_set_windows_msys2_test_path(poisson_arithmetic_probe)

add_test(NAME zero_supply_load_line_probe
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_zero_supply_load_line_probe.py
            --runner $<TARGET_FILE:vela_example_runner>)
vela_set_windows_msys2_test_path(zero_supply_load_line_probe)

add_test(NAME slot_ldmos_local_continuity_audit
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_audit_slot_ldmos_local_continuity)
set_tests_properties(slot_ldmos_local_continuity_audit PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_ldmos_local_continuity_audit)

add_test(NAME slot_ldmos_noavalanche_continuation
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_run_slot_ldmos_noavalanche_continuation
            tests.regression.test_slot_reference_frame
            tests.regression.test_slot_poly_equilibrium)
set_tests_properties(slot_ldmos_noavalanche_continuation PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_ldmos_noavalanche_continuation)

add_test(NAME slot_ldmos_idl_configuration
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_slot_idl_configuration)
set_tests_properties(slot_ldmos_idl_configuration PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_ldmos_idl_configuration)

add_test(NAME slot_ldmos_loadline_continuation
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_run_slot_ldmos_loadline_continuation
            tests.regression.test_run_slot_ldmos_bv_campaign
            tests.regression.test_slot_loadline_step_control
            tests.regression.test_slot_bounded_recovery
            tests.regression.test_slot_local_row_repair
            tests.regression.test_slot_probe_failure)
set_tests_properties(slot_ldmos_loadline_continuation PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_ldmos_loadline_continuation)

add_test(NAME slot_ldmos_ialmob_tools
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_slot_ldmos_ialmob_tools
            tests.regression.test_prepare_slot_ldmos_element_ialmob
            tests.regression.test_prepare_slot_ldmos_physics_controls
            tests.regression.test_slot_ldmos_energy_reference)
set_tests_properties(slot_ldmos_ialmob_tools PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "VELA_EXAMPLE_RUNNER=$<TARGET_FILE:vela_example_runner>")
vela_set_windows_msys2_test_path(slot_ldmos_ialmob_tools)

add_test(NAME dd_state_frame_translation
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_translate_dd_state.py)
vela_set_windows_msys2_test_path(dd_state_frame_translation)

add_test(NAME bv_performance_benchmarks
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_bv_performance_benchmarks)
set_tests_properties(bv_performance_benchmarks PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bv_performance_benchmarks)

add_test(NAME pn2d_config_templates
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_pn2d_config_templates.py)
vela_set_windows_msys2_test_path(pn2d_config_templates)

add_test(NAME pn2d_external_resistor_control
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_pn2d_external_resistor_control.py)
vela_set_windows_msys2_test_path(pn2d_external_resistor_control)

add_test(NAME pn2d_variants
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_pn2d_variants.py)
vela_set_windows_msys2_test_path(pn2d_variants)

add_test(NAME pn2d_bv_m2_mixed_voronoi_self_consistent_control
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_pn2d_bv_m2_mixed_voronoi_self_consistent_control)
set_tests_properties(pn2d_bv_m2_mixed_voronoi_self_consistent_control PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(pn2d_bv_m2_mixed_voronoi_self_consistent_control)

add_test(NAME pn2d_node_volume_policy_default_acceptance
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_pn2d_node_volume_policy_default_acceptance)
set_tests_properties(pn2d_node_volume_policy_default_acceptance PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(pn2d_node_volume_policy_default_acceptance)

add_test(NAME sentaurus_import_tools
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_sentaurus_import_tools.py)
vela_set_windows_msys2_test_path(sentaurus_import_tools)

if(VELA_HAS_OGAWA_TDR)
    add_test(NAME sdevice_ogawa_tdr
        COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_ogawa_tdr)
    set_tests_properties(sdevice_ogawa_tdr PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    vela_set_windows_msys2_test_path(sdevice_ogawa_tdr)
    set_property(TEST sdevice_ogawa_tdr APPEND PROPERTY ENVIRONMENT
        "VELA_SENTAURUS_IMPORT=$<TARGET_FILE:sentaurus_import>"
        "VELA_SD_SIM=$<TARGET_FILE:sd-sim>")
    add_test(NAME sdevice_tdr_format_solves
        COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_tdr_roundtrip.TdrFormatSolves)
    add_test(NAME sdevice_dfise_tdr_roundtrip
        COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_tdr_roundtrip.DfiseTdrRoundTrip)
    foreach(_tdr_test IN ITEMS sdevice_tdr_format_solves sdevice_dfise_tdr_roundtrip)
        set_tests_properties(${_tdr_test} PROPERTIES
            WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} LABELS "sdevice;tdr" TIMEOUT 600)
        vela_set_windows_msys2_test_path(${_tdr_test})
        set_property(TEST ${_tdr_test} APPEND PROPERTY ENVIRONMENT
            "VELA_SENTAURUS_IMPORT=$<TARGET_FILE:sentaurus_import>"
            "VELA_SD_SIM=$<TARGET_FILE:sd-sim>")
    endforeach()
endif()

add_test(NAME simplemos_m2_tdr_gate
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_tdr_gate)
set_tests_properties(simplemos_m2_tdr_gate PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m2_tdr_gate)

foreach(_simplemos_contract IN ITEMS historical_provenance engineering_join regression_exit_capture engineering_codespaces reference_package mobility_field_audit evidence_archive raw_archive)
    add_test(NAME simplemos_${_simplemos_contract}
        COMMAND ${Python3_EXECUTABLE} -m unittest
                tests.regression.test_simplemos_${_simplemos_contract})
    set_tests_properties(simplemos_${_simplemos_contract} PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    vela_set_windows_msys2_test_path(simplemos_${_simplemos_contract})
endforeach()

add_test(NAME simplemos_engineering_evidence_audit
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_simplemos_engineering_audit.py)
set_tests_properties(simplemos_engineering_evidence_audit PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_engineering_evidence_audit)

add_test(NAME simplemos_engineering_matrix_contract
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_simplemos_engineering_matrix.py)
set_tests_properties(simplemos_engineering_matrix_contract PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_engineering_matrix_contract)

add_test(NAME simplemos_m3_workflow
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m3_workflow)
set_tests_properties(simplemos_m3_workflow PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m3_workflow)

add_test(NAME simplemos_m4_controlled_matrix
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m4_controlled_matrix)
set_tests_properties(simplemos_m4_controlled_matrix PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m4_controlled_matrix)

add_test(NAME simplemos_m8_original_matrix
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m8_original_matrix)
set_tests_properties(simplemos_m8_original_matrix PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m8_original_matrix)

add_test(NAME simplemos_m9_hfs_diagnostics
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m9_hfs_diagnostics)
set_tests_properties(simplemos_m9_hfs_diagnostics PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m9_hfs_diagnostics)

add_test(NAME simplemos_m10_fixed_state_replay
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m10_fixed_state_replay)
set_tests_properties(simplemos_m10_fixed_state_replay PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m10_fixed_state_replay)

add_test(NAME simplemos_m11_mobility_factorial
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m11_mobility_factorial)
set_tests_properties(simplemos_m11_mobility_factorial PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m11_mobility_factorial)

add_test(NAME simplemos_m12_terminal_sensitivity
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m12_terminal_sensitivity)
set_tests_properties(simplemos_m12_terminal_sensitivity PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m12_terminal_sensitivity)

add_test(NAME simplemos_m13_spatial_attribution
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m13_spatial_attribution)
set_tests_properties(simplemos_m13_spatial_attribution PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m13_spatial_attribution)

add_test(NAME simplemos_m14_adjoint_attribution
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m14_adjoint_attribution)
set_tests_properties(simplemos_m14_adjoint_attribution PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m14_adjoint_attribution)

add_test(NAME simplemos_m15_operator_adjoint
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m15_operator_adjoint)
set_tests_properties(simplemos_m15_operator_adjoint PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m15_operator_adjoint)

add_test(NAME simplemos_m16_transport_factor
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m16_transport_factor)
set_tests_properties(simplemos_m16_transport_factor PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m16_transport_factor)

add_test(NAME simplemos_m17_sg_secant
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m17_sg_secant)
set_tests_properties(simplemos_m17_sg_secant PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m17_sg_secant)

add_test(NAME simplemos_m18_qf_edge_localization
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m18_qf_edge_localization)
set_tests_properties(simplemos_m18_qf_edge_localization PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m18_qf_edge_localization)

add_test(NAME simplemos_m19_drain_cut_audit
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_simplemos_m19_drain_cut_audit)
set_tests_properties(simplemos_m19_drain_cut_audit PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m19_drain_cut_audit)

add_test(NAME simplemos_m20_drain_adjacent_row_audit
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m20_drain_adjacent_row_audit)
set_tests_properties(simplemos_m20_drain_adjacent_row_audit PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m20_drain_adjacent_row_audit)

add_test(NAME simplemos_m21_incident_edge_balance
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m21_incident_edge_balance)
set_tests_properties(simplemos_m21_incident_edge_balance PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m21_incident_edge_balance)

add_test(NAME simplemos_m22_n23_hfs_deep_off
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m22_n23_hfs_deep_off)
set_tests_properties(simplemos_m22_n23_hfs_deep_off PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m22_n23_hfs_deep_off)

add_test(NAME simplemos_m23_numerical_resolvability
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m23_numerical_resolvability)
set_tests_properties(simplemos_m23_numerical_resolvability PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m23_numerical_resolvability)

add_test(NAME simplemos_m24_contact_boundary_audit
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m24_contact_boundary_audit)
set_tests_properties(simplemos_m24_contact_boundary_audit PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m24_contact_boundary_audit)

add_test(NAME simplemos_m25_qf_reference_transform_audit
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m25_qf_reference_transform_audit)
set_tests_properties(simplemos_m25_qf_reference_transform_audit PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m25_qf_reference_transform_audit)

add_test(NAME simplemos_m26_first_layer_feedback_audit
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m26_first_layer_feedback_audit)
set_tests_properties(simplemos_m26_first_layer_feedback_audit PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m26_first_layer_feedback_audit)

add_test(NAME simplemos_m27_cross_solver_response_audit
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m27_cross_solver_response_audit)
set_tests_properties(simplemos_m27_cross_solver_response_audit PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m27_cross_solver_response_audit)

add_test(NAME simplemos_m28_exact_bias_path_audit
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m28_exact_bias_path_audit)
set_tests_properties(simplemos_m28_exact_bias_path_audit PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m28_exact_bias_path_audit)

add_test(NAME simplemos_m29_bgn_srh_factorial
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m29_bgn_srh_factorial)
set_tests_properties(simplemos_m29_bgn_srh_factorial PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m29_bgn_srh_factorial)

add_test(NAME simplemos_m30_double_off_causal_closure
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m30_double_off_causal_closure)
set_tests_properties(simplemos_m30_double_off_causal_closure PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m30_double_off_causal_closure)

add_test(NAME simplemos_m31_minority_poisson_perturbation
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m31_minority_poisson_perturbation)
set_tests_properties(simplemos_m31_minority_poisson_perturbation PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m31_minority_poisson_perturbation)

add_test(NAME simplemos_m32_electron_qf_scaled_perturbation
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m32_electron_qf_scaled_perturbation)
set_tests_properties(simplemos_m32_electron_qf_scaled_perturbation PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m32_electron_qf_scaled_perturbation)

add_test(NAME simplemos_m33_region_resolved_interface_assembly
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m33_region_resolved_interface_assembly)
set_tests_properties(simplemos_m33_region_resolved_interface_assembly PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m33_region_resolved_interface_assembly)

add_test(NAME simplemos_m34_sentaurus_interface_box_probe
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m34_sentaurus_interface_box_probe)
set_tests_properties(simplemos_m34_sentaurus_interface_box_probe PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m34_sentaurus_interface_box_probe)

add_test(NAME simplemos_m35_signed_average_box_assembly
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m35_signed_average_box_assembly)
set_tests_properties(simplemos_m35_signed_average_box_assembly PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m35_signed_average_box_assembly)

add_test(NAME simplemos_m36_boundary_contact_measure_audit
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m36_boundary_contact_measure_audit)
set_tests_properties(simplemos_m36_boundary_contact_measure_audit PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m36_boundary_contact_measure_audit)

add_test(NAME simplemos_m37_measure_contact_qf_ablation
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m37_measure_contact_qf_ablation)
set_tests_properties(simplemos_m37_measure_contact_qf_ablation PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m37_measure_contact_qf_ablation)

add_test(NAME simplemos_m38_ldmos_mechanism_crosscheck
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m38_ldmos_mechanism_crosscheck)
set_tests_properties(simplemos_m38_ldmos_mechanism_crosscheck PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m38_ldmos_mechanism_crosscheck)

add_test(NAME simplemos_m39_bgn_chain_first_divergence
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m39_bgn_chain_first_divergence)
set_tests_properties(simplemos_m39_bgn_chain_first_divergence PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m39_bgn_chain_first_divergence)

add_test(NAME simplemos_m40_true_no_bgn_factorial
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m40_true_no_bgn_factorial)
set_tests_properties(simplemos_m40_true_no_bgn_factorial PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m40_true_no_bgn_factorial)

add_test(NAME simplemos_m41_equal_ni_flux_ablation
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m41_equal_ni_flux_ablation)
set_tests_properties(simplemos_m41_equal_ni_flux_ablation PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m41_equal_ni_flux_ablation)

add_test(NAME simplemos_m42_no_bgn_self_consistent_interaction
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m42_no_bgn_self_consistent_interaction)
set_tests_properties(simplemos_m42_no_bgn_self_consistent_interaction PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m42_no_bgn_self_consistent_interaction)

add_test(NAME simplemos_m43_sg_kernel_consistency
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m43_sg_kernel_consistency)
set_tests_properties(simplemos_m43_sg_kernel_consistency PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m43_sg_kernel_consistency)

add_test(NAME simplemos_m44_qf_coordinate_consistency
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m44_qf_coordinate_consistency)
set_tests_properties(simplemos_m44_qf_coordinate_consistency PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m44_qf_coordinate_consistency)

add_test(NAME simplemos_m45_post_qf_rebaseline
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m45_post_qf_rebaseline)
set_tests_properties(simplemos_m45_post_qf_rebaseline PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m45_post_qf_rebaseline)

add_test(NAME simplemos_m46_full_matrix_requalification
         COMMAND ${Python3_EXECUTABLE} -m unittest
                 tests.regression.test_simplemos_m46_full_matrix_requalification)
set_tests_properties(simplemos_m46_full_matrix_requalification PROPERTIES
                     WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(simplemos_m46_full_matrix_requalification)

add_test(NAME transportmodels_fixed_contract
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_transportmodels_fixed_contract)
set_tests_properties(transportmodels_fixed_contract PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(transportmodels_fixed_contract)

add_test(NAME slot_ldmos_bvds_preparation
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_prepare_slot_ldmos_bvds)
set_tests_properties(slot_ldmos_bvds_preparation PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_ldmos_bvds_preparation)

add_test(NAME slot_ldmos_bvds_reference_analysis
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_analyze_slot_ldmos_bvds_reference)
set_tests_properties(slot_ldmos_bvds_reference_analysis PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_ldmos_bvds_reference_analysis)

add_test(NAME slot_ldmos_jvp_audit_preparation
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_prepare_slot_ldmos_jvp_audit)
set_tests_properties(slot_ldmos_jvp_audit_preparation PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_ldmos_jvp_audit_preparation)

add_test(NAME sentaurus_vm_reference_runner
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_vm_reference_runner)
set_tests_properties(sentaurus_vm_reference_runner PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_vm_reference_runner)

add_test(NAME slot_linear_quality
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_slot_linear_quality)
set_tests_properties(slot_linear_quality PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_linear_quality)

add_test(NAME slot_population_acceptance
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_slot_population_acceptance)
set_tests_properties(slot_population_acceptance PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(slot_population_acceptance)
add_test(NAME sentaurus2022_sde_fixture_oracle
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus2022_sde_fixture_vm
            tests.regression.test_sentaurus2022_sde_oracle)
set_tests_properties(sentaurus2022_sde_fixture_oracle PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus2022_sde_fixture_oracle)

add_test(NAME templates_ldmos_phase01_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_templates_ldmos_phase01)
set_tests_properties(templates_ldmos_phase01_regression PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(templates_ldmos_phase01_regression)

add_test(NAME templates_ldmos_linked_d5_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_templates_ldmos_linked_d5)
set_tests_properties(templates_ldmos_linked_d5_regression PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(templates_ldmos_linked_d5_regression)

add_test(NAME templates_ldmos_reference_fixture
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_ldmos_reference_fixture)
set_tests_properties(templates_ldmos_reference_fixture PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(templates_ldmos_reference_fixture)

add_test(NAME templates_ldmos_backend_statistics_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_templates_ldmos_backend_statistics)
set_tests_properties(templates_ldmos_backend_statistics_regression PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(templates_ldmos_backend_statistics_regression)

add_test(NAME templates_ldmos_fermi_materials_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_prepare_templates_ldmos_fermi_materials)
set_tests_properties(templates_ldmos_fermi_materials_regression PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(templates_ldmos_fermi_materials_regression)

add_test(NAME templates_ldmos_electrothermal_input_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_templates_ldmos_electrothermal)
set_tests_properties(templates_ldmos_electrothermal_input_regression PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(templates_ldmos_electrothermal_input_regression)
set_property(TEST templates_ldmos_electrothermal_input_regression APPEND PROPERTY
    ENVIRONMENT "VELA_ELECTROTHERMAL_PROBE=$<TARGET_FILE:electrothermal_probe>")

add_test(NAME templates_ldmos_local_physics_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_templates_ldmos_local_physics)
set_tests_properties(templates_ldmos_local_physics_regression PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(templates_ldmos_local_physics_regression)
set_property(TEST templates_ldmos_local_physics_regression APPEND PROPERTY
    ENVIRONMENT "VELA_SILICON_THERMAL_PROBE=$<TARGET_FILE:silicon_thermal_probe>")

add_test(NAME templates_ldmos_thermal_gates_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_templates_ldmos_thermal)
set_tests_properties(templates_ldmos_thermal_gates_regression PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(templates_ldmos_thermal_gates_regression)

add_test(NAME templates_ldmos_joint_local_fields_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_templates_ldmos_joint_local_fields)
set_tests_properties(templates_ldmos_joint_local_fields_regression PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(templates_ldmos_joint_local_fields_regression)

add_test(NAME dc_worker_protocol
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_dc_worker.py
            --runner $<TARGET_FILE:vela_example_runner>)
set_tests_properties(dc_worker_protocol PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(dc_worker_protocol)

# Historical VDS1/FlatBuffers/NPY worker experiments are retired.
# Production state coverage is registered above as state_archive_*.

add_test(NAME ldmos_production_export_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_ldmos_production_export)
set_tests_properties(ldmos_production_export_regression PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(ldmos_production_export_regression)

add_test(NAME electrothermal_dc_runner_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_electrothermal_dc_runner)
set_tests_properties(electrothermal_dc_runner_regression PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(electrothermal_dc_runner_regression)
set_property(TEST electrothermal_dc_runner_regression APPEND PROPERTY
    ENVIRONMENT "VELA_RUNNER=$<TARGET_FILE:vela_example_runner>")

add_test(NAME ialmob_probe_protocol
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_ialmob_probe.py
            --runner $<TARGET_FILE:ialmob_probe>)
set_tests_properties(ialmob_probe_protocol PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(ialmob_probe_protocol)
add_test(NAME ialmob_element_probes_protocol
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_ialmob_element_probes.py
            --geometry $<TARGET_FILE:ialmob_geometry_probe>
            --element $<TARGET_FILE:ialmob_element_probe>)
vela_set_windows_msys2_test_path(ialmob_element_probes_protocol)
add_test(NAME ialmob_element_avalanche_probe_protocol
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_ialmob_element_avalanche_probe.py
            --runner $<TARGET_FILE:ialmob_element_avalanche_probe>)
vela_set_windows_msys2_test_path(ialmob_element_avalanche_probe_protocol)

add_test(NAME sentaurus_sde_frontend
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_sde_frontend)
set_tests_properties(sentaurus_sde_frontend PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_sde_frontend)

add_test(NAME sentaurus2022_sde_semantics
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus2022_sde_semantics)
set_tests_properties(sentaurus2022_sde_semantics PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus2022_sde_semantics)

add_test(NAME sentaurus_device_e2e_contract
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_device_e2e_contract)
set_tests_properties(sentaurus_device_e2e_contract PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_device_e2e_contract)

add_test(NAME sentaurus_parameter_ir
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_parameter_ir)
set_tests_properties(sentaurus_parameter_ir PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_parameter_ir)

add_test(NAME sentaurus_parameter_map
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_parameter_map)
set_tests_properties(sentaurus_parameter_map PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_parameter_map)

add_test(NAME sdevice_contracts
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sdevice_contracts)
set_tests_properties(sdevice_contracts PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_contracts)

add_test(NAME sdevice_cmd_parser
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sdevice_cmd_parser)
set_tests_properties(sdevice_cmd_parser PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_cmd_parser)

add_test(NAME sdevice_plt_writer
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sdevice_plt_writer)
set_tests_properties(sdevice_plt_writer PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_plt_writer)

add_test(NAME sdevice_reference_artifacts
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_reference_artifacts)
set_tests_properties(sdevice_reference_artifacts PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_reference_artifacts)

add_test(NAME sdevice_mesh_import
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sdevice_mesh_import)
set_tests_properties(sdevice_mesh_import PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_mesh_import)
set_property(TEST sdevice_mesh_import APPEND PROPERTY ENVIRONMENT
    "VELA_EXAMPLE_RUNNER=$<TARGET_FILE:vela_example_runner>"
    "VELA_SENTAURUS_IMPORT=$<TARGET_FILE:sentaurus_import>")

add_test(NAME sdevice_vela_launcher
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_vela_launcher)
set_tests_properties(sdevice_vela_launcher PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_vela_launcher)
set_property(TEST sdevice_vela_launcher APPEND PROPERTY
    ENVIRONMENT "VELA_LAUNCHER=$<TARGET_FILE:vela>" "SD_SIM_LAUNCHER=$<TARGET_FILE:sd-sim>")

add_test(NAME sdevice_materials
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sdevice_materials)
set_tests_properties(sdevice_materials PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_materials)

add_test(NAME wp14_remaining_sources
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_wp14_remaining_sources)
set_tests_properties(wp14_remaining_sources PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(wp14_remaining_sources)

add_test(NAME wp14_external_recovery
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_wp14_external_recovery)
set_tests_properties(wp14_external_recovery PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(wp14_external_recovery)

add_test(NAME wp14_zero_qs
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_wp14_zero_qs)
set_tests_properties(wp14_zero_qs PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(wp14_zero_qs)

add_test(NAME bvmethods_original_reference
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_bvmethods_original_reference)
set_tests_properties(bvmethods_original_reference PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bvmethods_original_reference)

add_test(NAME bvmethods_sg_representation_contract
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sg_representation_contract)
set_tests_properties(bvmethods_sg_representation_contract PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bvmethods_sg_representation_contract)

add_test(NAME bvmethods_sg_rhs_binding
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sg_rhs_binding)
set_tests_properties(bvmethods_sg_rhs_binding PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bvmethods_sg_rhs_binding)

add_test(NAME bvmethods_matched_direction
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_matched_direction)
set_tests_properties(bvmethods_matched_direction PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bvmethods_matched_direction)

add_test(NAME bvmethods_nonlocalpath_contract
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_bvmethods_nonlocalpath_contract)
set_tests_properties(bvmethods_nonlocalpath_contract PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bvmethods_nonlocalpath_contract)

add_test(NAME bvmethods_nonlocalpath_collection_audit
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_nonlocalpath_collection_audit)
set_tests_properties(bvmethods_nonlocalpath_collection_audit PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bvmethods_nonlocalpath_collection_audit)

add_test(NAME wp14_gate_qs
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_wp14_gate_qs)
set_tests_properties(wp14_gate_qs PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(wp14_gate_qs)

add_test(NAME schottky_reference_workflow
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_schottky_reference_workflow)
set_tests_properties(schottky_reference_workflow PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(schottky_reference_workflow)

add_test(NAME sdevice_keyword_matrix
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_keyword_behavior.KeywordMatrix)
add_test(NAME sdevice_keyword_behavior
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_keyword_behavior.KeywordSolves)
foreach(_keyword_test IN ITEMS sdevice_keyword_matrix sdevice_keyword_behavior)
    set_tests_properties(${_keyword_test} PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} LABELS "sdevice" TIMEOUT 600)
    vela_set_windows_msys2_test_path(${_keyword_test})
endforeach()
set_property(TEST sdevice_keyword_behavior APPEND PROPERTY ENVIRONMENT "VELA_SD_SIM=$<TARGET_FILE:sd-sim>")

add_test(NAME sdevice_baseline_tools
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_baseline)
set_tests_properties(sdevice_baseline_tools PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_baseline_tools)

add_test(NAME sdevice_deck_emit
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_deck_emit)
set_tests_properties(sdevice_deck_emit PROPERTIES
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_deck_emit)
set_property(TEST sdevice_deck_emit APPEND PROPERTY ENVIRONMENT
    "VELA_EXAMPLE_RUNNER=$<TARGET_FILE:vela_example_runner>")

add_test(NAME sdevice_orchestrator
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_orchestrator)
set_tests_properties(sdevice_orchestrator PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_orchestrator)
set_property(TEST sdevice_orchestrator APPEND PROPERTY ENVIRONMENT
    "VELA_EXAMPLE_RUNNER=$<TARGET_FILE:vela_example_runner>"
    "VELA_LAUNCHER=$<TARGET_FILE:vela>"
    "VELA_BIN=${CMAKE_CURRENT_BINARY_DIR}/bin")
if(TARGET vela_example_runner_extended80)
    set_property(TEST sdevice_orchestrator APPEND PROPERTY ENVIRONMENT
        "VELA_TEST_REGIONAL_RUNNER=$<TARGET_FILE:vela_example_runner_extended80>")
endif()
if(TARGET sentaurus_import)
    set_property(TEST sdevice_orchestrator APPEND PROPERTY ENVIRONMENT
        "VELA_SENTAURUS_IMPORT=$<TARGET_FILE:sentaurus_import>")
endif()

add_test(NAME sdevice_acceptance_tools
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sdevice_acceptance)
set_tests_properties(sdevice_acceptance_tools PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_acceptance_tools)
add_test(NAME sds_workbench_results
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sds_workbench_results)
set_tests_properties(sds_workbench_results PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sds_workbench_results)
foreach(_vela_wp11_test package_smoke concurrency)
    add_test(NAME sdevice_${_vela_wp11_test}
        COMMAND ${Python3_EXECUTABLE} -m unittest -v tests.regression.test_sdevice_${_vela_wp11_test})
    set_tests_properties(sdevice_${_vela_wp11_test} PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} LABELS "sdevice;packaging"
        TIMEOUT 300)
    vela_set_windows_msys2_test_path(sdevice_${_vela_wp11_test})
    set_property(TEST sdevice_${_vela_wp11_test} APPEND PROPERTY ENVIRONMENT
        "VELA_LAUNCHER=$<TARGET_FILE:vela>")
endforeach()
add_test(NAME sdevice_e2e_gates
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/sdevice_acceptance.py
        --case gates --output-dir ${CMAKE_CURRENT_BINARY_DIR}/sdevice_acceptance
        --launcher $<TARGET_FILE:vela>)
set_tests_properties(sdevice_e2e_gates PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} LABELS "sdevice;reference")
vela_set_windows_msys2_test_path(sdevice_e2e_gates)

include(cmake/SdsCaseLabels.cmake)
set(_sdevice_ctest_tdr_args --tdr-format=hdf5)
option(VELA_ENABLE_PN2D_CI "Register the full PN2D GRD/DAT numerical and modeling suite" OFF)
if(VELA_ENABLE_PN2D_CI)
    if(NOT VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12")
        message(FATAL_ERROR "The PN2D CI reference suite requires VELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12")
    endif()
    set(_pn2d_ci_runner ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_pn2d_ci.py)
    set(_pn2d_ci_args --reference ${CMAKE_CURRENT_BINARY_DIR}/pn2d-reference
                      --output ${CMAKE_CURRENT_BINARY_DIR}/pn2d-reports)
    add_test(NAME pn2d_ci_stage
        COMMAND ${Python3_EXECUTABLE} ${_pn2d_ci_runner} stage ${_pn2d_ci_args})
    # Seed the scheduler for a fresh Release build with no CTest timing history.
    set_tests_properties(pn2d_ci_stage PROPERTIES FIXTURES_SETUP pn2d_ci_reference
        LABELS pn2d-ci COST 380)
    add_test(NAME sdevice_solve_continuation
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_sdevice_continuation.py
            --launcher $<TARGET_FILE:sd-sim> ${_pn2d_ci_args})
    set_tests_properties(sdevice_solve_continuation PROPERTIES
        FIXTURES_REQUIRED pn2d_ci_reference LABELS "pn2d-ci;sdevice" TIMEOUT 1200)
    vela_set_windows_msys2_test_path(sdevice_solve_continuation)
    set(_pn2d_ci_cases 0v iv bv)
    foreach(_variant P0 P1 P2 P3 D1 D2 G1 G2)
        list(APPEND _pn2d_ci_cases ${_variant}-forward ${_variant}-reverse)
    endforeach()
    foreach(_case IN LISTS _pn2d_ci_cases)
        set(_pn2d_solver_args)
        if(TARGET PkgConfig::UMFPACK AND (_case STREQUAL "bv" OR _case MATCHES "-(forward|reverse)$"))
            list(APPEND _pn2d_solver_args --linear-solver umfpack)
        endif()
        set(_pn2d_vtu_args)
        if(_case STREQUAL "0v")
            list(APPEND _pn2d_vtu_args --vtu-ascii)
        endif()
        add_test(NAME pn2d_ci_${_case}
            COMMAND ${Python3_EXECUTABLE} ${_pn2d_ci_runner} ${_case} ${_pn2d_ci_args}
                --launcher $<TARGET_FILE:sd-sim> ${_pn2d_solver_args} ${_pn2d_vtu_args} ${_sdevice_ctest_tdr_args})
        set_tests_properties(pn2d_ci_${_case} PROPERTIES
            FIXTURES_REQUIRED pn2d_ci_reference LABELS "pn2d-ci;sdevice" TIMEOUT 5400)
        vela_label_sds_case(pn2d_ci_${_case})
        if(_case STREQUAL "bv")
            set_property(TEST pn2d_ci_${_case} PROPERTY COST 375)
        elseif(_case MATCHES "-forward$")
            set_property(TEST pn2d_ci_${_case} PROPERTY COST 270)
        elseif(_case MATCHES "-reverse$")
            set_property(TEST pn2d_ci_${_case} PROPERTY COST 100)
        endif()
        vela_set_windows_msys2_test_path(pn2d_ci_${_case})
    endforeach()
    set(_pn2d_obtuse_solver)
    if(TARGET PkgConfig::UMFPACK)
        list(APPEND _pn2d_obtuse_solver --linear-solver umfpack)
    endif()
    foreach(_case IN ITEMS obtuse_delaunay obtuse_non_delaunay)
        add_test(NAME pn2d_ci_${_case}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_pn2d_obtuse_ci.py
                ${_case} ${_pn2d_ci_args} --launcher $<TARGET_FILE:sd-sim>
                ${_pn2d_obtuse_solver} ${_sdevice_ctest_tdr_args})
        set_tests_properties(pn2d_ci_${_case} PROPERTIES
            FIXTURES_REQUIRED pn2d_ci_reference LABELS "pn2d-ci;sdevice" TIMEOUT 5400 COST 375)
        vela_label_sds_case(pn2d_ci_${_case})
        vela_set_windows_msys2_test_path(pn2d_ci_${_case})
    endforeach()
    add_test(NAME pn2d_ci_sde
        COMMAND ${Python3_EXECUTABLE} ${_pn2d_ci_runner} sde ${_pn2d_ci_args})
    set_tests_properties(pn2d_ci_sde PROPERTIES LABELS "pn2d-ci;sde")
    vela_set_windows_msys2_test_path(pn2d_ci_stage)
    vela_set_windows_msys2_test_path(pn2d_ci_sde)
endif()

option(VELA_ENABLE_BVMETHODS_CI "Register the full BVMethods GRD/DAT regression" OFF)
if(VELA_ENABLE_BVMETHODS_CI)
    if(NOT VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12" OR NOT VELA_ENABLE_MKL_PARDISO)
        message(FATAL_ERROR "BVMethods CI requires sentaurus_u2022_12 constants and oneMKL PARDISO support")
    endif()
    set(_bvmethods_ci_runner ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_bvmethods_ci.py)
    set(_bvmethods_ci_output ${CMAKE_CURRENT_BINARY_DIR}/bvmethods-reports)
    set(VELA_BVMETHODS_TDX "" CACHE FILEPATH "Optional tdx executable for regenerating BVMethods test inputs")
    set(VELA_BVMETHODS_TDR "" CACHE FILEPATH "Original BVMethods n1_msh.tdr for optional TDX export")
    set(_bvmethods_stage_args)
    if(VELA_BVMETHODS_TDX AND VELA_BVMETHODS_TDR)
        list(APPEND _bvmethods_stage_args --tdx "${VELA_BVMETHODS_TDX}" --tdr "${VELA_BVMETHODS_TDR}")
    elseif(VELA_BVMETHODS_TDX OR VELA_BVMETHODS_TDR)
        message(FATAL_ERROR "Set both VELA_BVMETHODS_TDX and VELA_BVMETHODS_TDR to regenerate BVMethods inputs")
    endif()
    add_test(NAME bvmethods_ci_stage COMMAND ${Python3_EXECUTABLE} ${_bvmethods_ci_runner}
        stage --output ${_bvmethods_ci_output} ${_bvmethods_stage_args})
    set_tests_properties(bvmethods_ci_stage PROPERTIES FIXTURES_SETUP bvmethods_ci_inputs
        LABELS bvmethods-ci COST 265)
    add_test(NAME bvmethods_ci_full_bv COMMAND ${Python3_EXECUTABLE} ${_bvmethods_ci_runner}
        run --output ${_bvmethods_ci_output} --launcher $<TARGET_FILE:sd-sim> ${_sdevice_ctest_tdr_args})
    set_tests_properties(bvmethods_ci_full_bv PROPERTIES
        FIXTURES_REQUIRED bvmethods_ci_inputs LABELS "bvmethods-ci;sdevice" TIMEOUT 5400 COST 260)
    vela_label_sds_case(bvmethods_ci_full_bv)
    vela_set_windows_msys2_test_path(bvmethods_ci_stage)
    vela_set_windows_msys2_test_path(bvmethods_ci_full_bv)
    set_property(TEST bvmethods_ci_full_bv APPEND PROPERTY ENVIRONMENT
        "VELA_BVMETHODS_REUSE_TRI3_EVALUATIONS=1")
    foreach(_method IN ITEMS ABA_poisson ABA_coupled voltage2current)
        set(_test bvmethods_ci_${_method})
        add_test(NAME ${_test} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_bvmethods_method_ci.py ${_method}
            --output ${_bvmethods_ci_output}/${_method} --launcher $<TARGET_FILE:sd-sim> ${_sdevice_ctest_tdr_args})
        set_tests_properties(${_test} PROPERTIES
            FIXTURES_REQUIRED bvmethods_ci_inputs LABELS "bvmethods-ci;sdevice" TIMEOUT 5400)
        vela_label_sds_case(${_test})
        if(_method STREQUAL "voltage2current")
            set_property(TEST ${_test} PROPERTY COST 180)
        endif()
        vela_set_windows_msys2_test_path(${_test})
    endforeach()
endif()

option(VELA_ENABLE_REFERENCE_U2022_CI "Register the U-2022.12 sd-sim reference regressions" OFF)
set(_vela_bjtcurrentbc_default OFF)
if(VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12" AND VELA_ENABLE_MKL_PARDISO)
    set(_vela_bjtcurrentbc_default ON)
endif()
option(VELA_ENABLE_BJTCURRENTBC_CI "Register the strict Sentaurus BJTcurrentBC numerical comparison" ${_vela_bjtcurrentbc_default})
unset(_vela_bjtcurrentbc_default)
option(VELA_ENABLE_TRANSPORTMODELS_IDVD_CI "Register the TransportModels DD Id-Vd sd-sim qualification test" OFF)
set(_vela_transportmodels_idvg_default OFF)
if(VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12" AND VELA_ENABLE_MKL_PARDISO)
    set(_vela_transportmodels_idvg_default ON)
endif()
option(VELA_ENABLE_TRANSPORTMODELS_IDVG_CI "Register the TransportModels DD Id-Vg sd-sim regression" ${_vela_transportmodels_idvg_default})
unset(_vela_transportmodels_idvg_default)
option(VELA_ENABLE_TRANSPORTMODELS_DG_IDVD_CI "Register the TransportModels DG Id-Vd sd-sim qualification test" OFF)
option(VELA_ENABLE_TRANSPORTMODELS_DG_IDVG_CI "Register the TransportModels DG Id-Vg sd-sim qualification test" OFF)
option(VELA_ENABLE_SINGLEDEVICE_IDVG_CI "Register the SingleDevice linear and saturation DG Id-Vg sd-sim qualification test" OFF)
option(VELA_ENABLE_SDEVICE_RENAME_SOLVES "Solve original and renamed sd-sim fixtures" OFF)
set(VELA_RENAME_SLOT_INPUT_DIR "" CACHE PATH "Private SLOT IdVd and IdSat fixture directory")
set(VELA_RENAME_STI_INPUT_DIR "" CACHE PATH "Private STI BV fixture directory")

# A focused sd-sim build must supply the executables used by opt-in rename tests.
if(VELA_ENABLE_SDEVICE_RENAME_SOLVES)
    add_dependencies(sd-sim vela_example_runner)
endif()
if(VELA_RENAME_STI_INPUT_DIR)
    # Even --check verifies the availability of the wide arithmetic runner.
    if(NOT TARGET vela_example_runner_extended80 OR NOT TARGET sentaurus_import)
        message(FATAL_ERROR "STI rename checks require extended80 and TDR import")
    endif()
    add_dependencies(sd-sim vela_example_runner_extended80 sentaurus_import)
endif()

function(vela_register_rename case_name mode script)
    set(_test "sdevice_rename_${case_name}")
    set(_timeout 300)
    if(mode STREQUAL "solve")
        if(NOT VELA_ENABLE_SDEVICE_RENAME_SOLVES)
            return()
        endif()
        set(_test "${_test}_solve")
        set(_timeout 43200)
        if(case_name STREQUAL "sti_bv")
            set(_timeout 172800)
        endif()
    endif()
    add_test(NAME ${_test}
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${script}.py"
            --launcher $<TARGET_FILE:sd-sim> ${ARGN})
    set_tests_properties(${_test} PROPERTIES
        LABELS "sdevice;contact-roles;rename-${mode}" TIMEOUT ${_timeout})
    vela_set_windows_msys2_test_path(${_test})
    set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT "VELA_LINEAR_THREADS=1" "OMP_NUM_THREADS=1")
    if(case_name MATCHES "^igbt_" AND TARGET PkgConfig::UMFPACK)
        set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT "VELA_LINEAR_SOLVER=umfpack")
    elseif(case_name MATCHES "^(bjt|transportmodels_)")
        set_property(TEST ${_test} APPEND PROPERTY ENVIRONMENT "VELA_LINEAR_SOLVER=pardiso_mkl")
    endif()
endfunction()

function(vela_add_sdevice_rename_check case_name)
    vela_register_rename(${case_name} check check_sdevice_renaming --case ${case_name} --check)
    vela_register_rename(${case_name} solve check_sdevice_renaming --case ${case_name})
endfunction()

if(VELA_RENAME_SLOT_INPUT_DIR)
    foreach(_case idvd idsat)
        set(_args --inputs "${VELA_RENAME_SLOT_INPUT_DIR}" --case ${_case})
        vela_register_rename(slot_${_case} check check_slot_contact_roles ${_args} --check)
        vela_register_rename(slot_${_case} solve check_slot_contact_roles ${_args} --full)
    endforeach()
endif()
if(VELA_RENAME_STI_INPUT_DIR)
    vela_register_rename(sti_bv check check_sti_contact_roles --inputs "${VELA_RENAME_STI_INPUT_DIR}")
    vela_register_rename(sti_bv solve check_sti_contact_roles --inputs "${VELA_RENAME_STI_INPUT_DIR}" --full)
endif()

set(_reference_u2022_cases)
if(VELA_ENABLE_REFERENCE_U2022_CI)
    list(APPEND _reference_u2022_cases gate_contacts schottky_iv schottky_bank_rose schottky_bgn_partition bjt_m0 bjt_m1)
endif()
if(VELA_ENABLE_BJTCURRENTBC_CI)
    list(APPEND _reference_u2022_cases bjtcurrentbc)
endif()
if(VELA_ENABLE_TRANSPORTMODELS_IDVD_CI)
    list(APPEND _reference_u2022_cases transportmodels_idvd)
endif()
if(VELA_ENABLE_TRANSPORTMODELS_IDVG_CI)
    list(APPEND _reference_u2022_cases transportmodels_idvg)
endif()
if(VELA_ENABLE_TRANSPORTMODELS_DG_IDVD_CI)
    add_test(NAME sdevice_quantum_plot
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_sdevice_quantum_plot.py"
            --launcher $<TARGET_FILE:sd-sim>)
    set_tests_properties(sdevice_quantum_plot PROPERTIES
        LABELS "sdevice;reference-u2022" TIMEOUT 3600 SKIP_RETURN_CODE 77)
    vela_set_windows_msys2_test_path(sdevice_quantum_plot)
    list(APPEND _reference_u2022_cases transportmodels_dg_idvd)
endif()
if(VELA_ENABLE_TRANSPORTMODELS_DG_IDVG_CI)
    list(APPEND _reference_u2022_cases transportmodels_dg_idvg)
endif()
if(VELA_ENABLE_SINGLEDEVICE_IDVG_CI)
    list(APPEND _reference_u2022_cases singledevice_idvg_linear)
endif()
if(_reference_u2022_cases)
    if(NOT VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12" OR NOT VELA_ENABLE_MKL_PARDISO)
        message(FATAL_ERROR "The U-2022.12 reference regressions require sentaurus_u2022_12 and oneMKL PARDISO support")
    endif()
    set(_reference_u2022_schottky_solver sparselu)
    if(TARGET PkgConfig::UMFPACK)
        set(_reference_u2022_schottky_solver umfpack)
    endif()
    # Published VTUs for these measured cases saved less than 20% in binary.
    set(_reference_u2022_ascii_cases gate_contacts schottky_iv schottky_bank_rose schottky_bgn_partition bjt_m1)
    foreach(_case IN LISTS _reference_u2022_cases)
        if(_case MATCHES "^(bjt_m0|bjtcurrentbc|transportmodels_idvd)$")
            vela_add_sdevice_rename_check(${_case})
        endif()
        set(_reference_u2022_solver pardiso_mkl)
        if(_case STREQUAL "gate_contacts" OR _case MATCHES "^schottky_")
            set(_reference_u2022_solver ${_reference_u2022_schottky_solver})
        endif()
        set(_reference_u2022_dg_args)
        if(_case STREQUAL "transportmodels_dg_idvd" OR _case STREQUAL "singledevice_idvg_linear")
            set(_reference_u2022_dg_args --dg-coupling monolithic_box)
        endif()
        set(_reference_u2022_vtu_args)
        if(_case IN_LIST _reference_u2022_ascii_cases)
            list(APPEND _reference_u2022_vtu_args --vtu-ascii)
        endif()
        add_test(NAME reference_u2022_${_case}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_reference_u2022_ci.py
                ${_case} --launcher $<TARGET_FILE:sd-sim>
                --output ${CMAKE_CURRENT_BINARY_DIR}/reference-u2022-reports
                --linear-solver ${_reference_u2022_solver} ${_reference_u2022_dg_args}
                ${_reference_u2022_vtu_args} ${_sdevice_ctest_tdr_args})
        set(_reference_u2022_timeout 2400)
        if(_case MATCHES "^transportmodels_dg_" OR _case STREQUAL "singledevice_idvg_linear")
            set(_reference_u2022_timeout 3600)
        endif()
        set_tests_properties(reference_u2022_${_case} PROPERTIES
            LABELS "reference;reference-u2022" TIMEOUT ${_reference_u2022_timeout})
        if(_case STREQUAL "bjtcurrentbc" OR _case STREQUAL "transportmodels_idvg")
            set_tests_properties(reference_u2022_${_case} PROPERTIES SKIP_RETURN_CODE 77)
        endif()
        vela_label_sds_case(reference_u2022_${_case})
        vela_set_windows_msys2_test_path(reference_u2022_${_case})
        if(_case STREQUAL "gate_contacts" OR _case STREQUAL "schottky_iv")
            set(_switch_backends sparselu pardiso_mkl)
            if(TARGET PkgConfig::UMFPACK)
                list(APPEND _switch_backends umfpack)
            endif()
            foreach(_backend IN LISTS _switch_backends)
                set(_switch_test sdevice_solver_switch_${_case}_${_backend})
                add_test(NAME ${_switch_test}
                    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_reference_u2022_ci.py
                        ${_case} --launcher $<TARGET_FILE:sd-sim>
                        --output ${CMAKE_CURRENT_BINARY_DIR}/sdevice-solver-switch/${_backend}
                        --solver-via-cli --linear-solver ${_backend}
                        ${_reference_u2022_vtu_args} ${_sdevice_ctest_tdr_args})
                set_tests_properties(${_switch_test} PROPERTIES
                    LABELS "reference;reference-u2022;sdevice;solver-switch" TIMEOUT ${_reference_u2022_timeout})
                vela_set_windows_msys2_test_path(${_switch_test})
            endforeach()
        endif()
    endforeach()
    foreach(_time_and_case IN ITEMS "750;singledevice_idvg_linear" "750;transportmodels_dg_idvg" "560;transportmodels_dg_idvd"
            "340;bjtcurrentbc" "280;transportmodels_idvg" "230;transportmodels_idvd" "135;bjt_m1")
        list(GET _time_and_case 0 _estimated_seconds)
        list(GET _time_and_case 1 _case)
        if(TEST reference_u2022_${_case})
            set_property(TEST reference_u2022_${_case} PROPERTY COST ${_estimated_seconds})
        endif()
    endforeach()
endif()

option(VELA_ENABLE_STI_LDMOS_BV_CI "Register STI LDMOS off-state sd-sim regressions" OFF)
set(VELA_STI_LDMOS_BV_INPUT_DIR "" CACHE PATH "STI LDMOS BV fixture directory")
if(VELA_ENABLE_STI_LDMOS_BV_CI)
    if(NOT TARGET vela_example_runner_extended80 OR NOT TARGET sentaurus_import OR NOT VELA_HDF5_TARGET)
        message(FATAL_ERROR "STI BV requires extended80 and HDF5 TDR import")
    endif()
    if(NOT EXISTS "${VELA_STI_LDMOS_BV_INPUT_DIR}/pp2574_des.cmd")
        message(FATAL_ERROR "Set VELA_STI_LDMOS_BV_INPUT_DIR to the pp2574 fixture directory")
    endif()
    add_dependencies(sd-sim vela_example_runner_extended80 sentaurus_import)
    foreach(_case IN ITEMS input short full reference)
        add_test(NAME sti_ldmos_bv_${_case}
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/sti_ldmos_bv.py"
                --sd-sim "$<TARGET_FILE:sd-sim>" --case ${_case}
                --inputs "${VELA_STI_LDMOS_BV_INPUT_DIR}"
                --out "${CMAKE_CURRENT_BINARY_DIR}/sti_ldmos_bv")
        vela_set_windows_msys2_test_path(sti_ldmos_bv_${_case})
        set_tests_properties(sti_ldmos_bv_${_case} PROPERTIES
            LABELS "sti_ldmos_bv;external" TIMEOUT 86400 RUN_SERIAL TRUE)
    endforeach()
    set_tests_properties(sti_ldmos_bv_input PROPERTIES FIXTURES_SETUP sti_bv_input)
    set_tests_properties(sti_ldmos_bv_short PROPERTIES FIXTURES_REQUIRED sti_bv_input FIXTURES_SETUP sti_bv_short)
    set_tests_properties(sti_ldmos_bv_full PROPERTIES FIXTURES_REQUIRED sti_bv_short)
endif()

option(VELA_ENABLE_SLOT_LDMOS_CI "Register the SLOT LDMOS BVDS, IdVg and IdVd sd-sim regressions" OFF)
option(VELA_ENABLE_SLOT_LDMOS_IDSAT_CI "Register the SLOT LDMOS IDSAT sd-sim regression" OFF)
set(_slot_cases)
if(VELA_ENABLE_SLOT_LDMOS_CI)
    list(APPEND _slot_cases bvds idvg idvd)
endif()
if(VELA_ENABLE_SLOT_LDMOS_IDSAT_CI)
    list(APPEND _slot_cases idsat)
    set(VELA_SLOT_LDMOS_IDSAT_TDR_FORMAT "hdf5" CACHE STRING "Final SLOT IDSAT TDR format")
    set_property(CACHE VELA_SLOT_LDMOS_IDSAT_TDR_FORMAT PROPERTY STRINGS hdf5 ogawa)
    if(NOT VELA_SLOT_LDMOS_IDSAT_TDR_FORMAT MATCHES "^(hdf5|ogawa)$")
        message(FATAL_ERROR "VELA_SLOT_LDMOS_IDSAT_TDR_FORMAT must be hdf5 or ogawa")
    endif()
    if(VELA_SLOT_LDMOS_IDSAT_TDR_FORMAT STREQUAL "ogawa" AND NOT VELA_HAS_OGAWA_TDR
            AND NOT VELA_SLOT_LDMOS_SD_SIM)
        message(FATAL_ERROR "Ogawa SLOT IDSAT validation requires the native Ogawa TDR backend")
    endif()
endif()
if(_slot_cases)
    set(VELA_SLOT_LDMOS_SD_SIM "" CACHE FILEPATH "Optional sd-sim from a separately qualified SLOT runtime")
    set(_slot_launcher $<TARGET_FILE:sd-sim>)
    if(VELA_SLOT_LDMOS_SD_SIM)
        if(NOT EXISTS "${VELA_SLOT_LDMOS_SD_SIM}" OR IS_DIRECTORY "${VELA_SLOT_LDMOS_SD_SIM}")
            message(FATAL_ERROR "VELA_SLOT_LDMOS_SD_SIM must point to the sd-sim executable")
        endif()
        set(_slot_launcher "${VELA_SLOT_LDMOS_SD_SIM}")
    else()
        add_dependencies(sd-sim sentaurus_import vela_example_runner)
    endif()
    foreach(_slot_case IN LISTS _slot_cases)
        string(TOUPPER "${_slot_case}" _slot_case_upper)
        set(_slot_input_var VELA_SLOT_LDMOS_${_slot_case_upper}_CMD)
        set(${_slot_input_var} "" CACHE FILEPATH "Prepared SLOT LDMOS ${_slot_case_upper} CMD with its input package")
        if(NOT EXISTS "${${_slot_input_var}}" OR IS_DIRECTORY "${${_slot_input_var}}")
            message(FATAL_ERROR "Set ${_slot_input_var} to the prepared SLOT CMD to enable SLOT CTest coverage")
        endif()
        set(_slot_test slot_ldmos_${_slot_case}_sdevice)
        set(_slot_args)
        set(_slot_tdr_args ${_sdevice_ctest_tdr_args})
        if(_slot_case STREQUAL "idsat")
            set(_slot_tdr_args "--tdr-format=${VELA_SLOT_LDMOS_IDSAT_TDR_FORMAT}")
        endif()
        if(_slot_case STREQUAL "bvds" OR _slot_case STREQUAL "idvg")
            set(_slot_prefix VELA_SLOT_LDMOS_${_slot_case_upper})
            set(${_slot_prefix}_REFERENCE_DECK "" CACHE FILEPATH "SLOT IALMob reference deck")
            set(${_slot_prefix}_DFISE_GRID "" CACHE FILEPATH "DF-ISE export of the bound native SLOT grid")
            set(${_slot_prefix}_PARAMETER_SHA256 "" CACHE STRING "SHA-256 of the bound native SLOT PAR")
            set(${_slot_prefix}_POLY_PARAMETERS "" CACHE FILEPATH "Optional poly-Si parameter file for SLOT")
            set(${_slot_prefix}_POLY_SHA256 "" CACHE STRING "SHA-256 of the bound poly-Si parameter file")
            set(${_slot_prefix}_LOAD_STATES "" CACHE STRING "Alternating SLOT Load prefix and Vela HDF5 path")
            foreach(_key IN ITEMS REFERENCE_DECK DFISE_GRID PARAMETER_SHA256)
                if(NOT ${_slot_prefix}_${_key})
                    message(FATAL_ERROR "Set ${_slot_prefix}_${_key} for the explicit SLOT IALMob binding")
                endif()
            endforeach()
            list(APPEND _slot_args
                --slot-reference-deck "${${_slot_prefix}_REFERENCE_DECK}"
                --slot-dfise-grid "${${_slot_prefix}_DFISE_GRID}"
                --slot-parameter-sha256 "${${_slot_prefix}_PARAMETER_SHA256}")
            if(${_slot_prefix}_POLY_PARAMETERS OR ${_slot_prefix}_POLY_SHA256)
                if(NOT ${_slot_prefix}_POLY_PARAMETERS OR NOT ${_slot_prefix}_POLY_SHA256)
                    message(FATAL_ERROR "Both explicit SLOT poly-Si inputs are required")
                endif()
                list(APPEND _slot_args --slot-poly-parameters
                    "${${_slot_prefix}_POLY_PARAMETERS}" "${${_slot_prefix}_POLY_SHA256}")
            endif()
            set(_slot_load_states "${${_slot_prefix}_LOAD_STATES}")
            list(LENGTH _slot_load_states _slot_load_count)
            math(EXPR _slot_unpaired "${_slot_load_count} % 2")
            if(_slot_unpaired)
                message(FATAL_ERROR "Set ${_slot_prefix}_LOAD_STATES to prefix and HDF5 path pairs")
            endif()
            while(_slot_load_states)
                list(POP_FRONT _slot_load_states _prefix _state)
                list(APPEND _slot_args --slot-load-state "${_prefix}" "${_state}")
            endwhile()
        endif()
        if(_slot_case STREQUAL "idvd" OR _slot_case STREQUAL "idsat")
            set(_slot_par_var VELA_SLOT_LDMOS_${_slot_case_upper}_DEFAULT_PAR)
            set(${_slot_par_var} "" CACHE FILEPATH "Optional material defaults library for the ${_slot_case_upper} CMD")
            if(${_slot_par_var})
                if(NOT EXISTS "${${_slot_par_var}}" OR IS_DIRECTORY "${${_slot_par_var}}")
                    message(FATAL_ERROR "${_slot_par_var} must point to a material defaults PAR file")
                endif()
                list(APPEND _slot_args --default-par "${${_slot_par_var}}")
            endif()
        endif()
        add_test(NAME ${_slot_test}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_slot_ldmos_ci.py
                ${_slot_case} --cmd "${${_slot_input_var}}" --launcher "${_slot_launcher}"
                --output "${CMAKE_CURRENT_BINARY_DIR}/slot-ldmos-reports" ${_slot_args} ${_slot_tdr_args})
        set_tests_properties(${_slot_test} PROPERTIES LABELS "slot-ldmos;sdevice"
            TIMEOUT 14400 RESOURCE_LOCK vela_heavy_sim)
        vela_set_windows_msys2_test_path(${_slot_test})
    endforeach()
endif()
option(VELA_ENABLE_TRENCHGATE_NMOS_CI "Register TrenchGate NMOS 2D field and IV regressions" OFF)
set(VELA_TRENCHGATE_NMOS_DATA "" CACHE PATH "Qualified TrenchGate NMOS input and native reference directory")
if(VELA_ENABLE_TRENCHGATE_NMOS_CI)
    if(NOT TARGET PkgConfig::UMFPACK OR NOT TARGET vela_example_runner_extended80
       OR NOT VELA_ENABLE_HDF5_STATE OR NOT VELA_HDF5_TARGET
       OR NOT VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12")
        message(FATAL_ERROR "TrenchGate NMOS requires UMFPACK, extended80, HDF5 state and sentaurus_u2022_12")
    endif()
    if(NOT VELA_TRENCHGATE_NMOS_DATA)
        set(VELA_TRENCHGATE_NMOS_DATA "$ENV{VELA_TRENCHGATE_NMOS_DATA}")
    endif()
    set(_tg_inputs "${CMAKE_CURRENT_SOURCE_DIR}/scripts/trenchgate_nmos_inputs.py")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_tg_inputs}")
    set(_tg_args)
    if(NOT VELA_TRENCHGATE_NMOS_DATA)
        set(_tg_dir "${CMAKE_CURRENT_SOURCE_DIR}/reference_tcad/trenchgate_nmos_sentaurus2024/ci_v2024_03")
        file(SHA256 "${_tg_dir}/fixture.sha256" _tg_key)
        string(SUBSTRING "${_tg_key}" 0 16 _tg_key)
        set(VELA_TRENCHGATE_NMOS_DATA "${CMAKE_CURRENT_BINARY_DIR}/trenchgate-nmos/${_tg_key}/data")
        set(_tg_args --fixtures "${_tg_dir}")
        foreach(_file IN ITEMS fixture.sha256 manifest.json shared-v1.tar.gz idvg-v1.tar.gz
                               idvd-v1.tar.gz diode-v1.tar.gz bvds-v1.tar.gz)
            set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_tg_dir}/${_file}")
        endforeach()
    elseif(NOT IS_DIRECTORY "${VELA_TRENCHGATE_NMOS_DATA}")
        message(FATAL_ERROR "Invalid VELA_TRENCHGATE_NMOS_DATA directory: ${VELA_TRENCHGATE_NMOS_DATA}")
    endif()
    get_filename_component(VELA_TRENCHGATE_NMOS_DATA "${VELA_TRENCHGATE_NMOS_DATA}" ABSOLUTE)
    message(STATUS "TrenchGate NMOS data: ${VELA_TRENCHGATE_NMOS_DATA}")
    execute_process(COMMAND "${Python3_EXECUTABLE}" -B "${_tg_inputs}" ${_tg_args}
        --data "${VELA_TRENCHGATE_NMOS_DATA}" COMMAND_ERROR_IS_FATAL ANY)
    add_dependencies(sd-sim vela_example_runner vela_example_runner_extended80)
    foreach(_case IN ITEMS idvg idvd diode bvds)
        set(_name "${_case}")
        if(_case STREQUAL "diode")
            set(_name "diode_iv")
        endif()
        set(_test trenchgate_nmos_2d_${_name}_sdevice)
        add_test(NAME ${_test} COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_trenchgate_nmos_ci.py"
            --case ${_case} --launcher $<TARGET_FILE:sd-sim>
            --data "${VELA_TRENCHGATE_NMOS_DATA}"
            --report "${CMAKE_CURRENT_BINARY_DIR}/trenchgate-nmos-reports")
        set_tests_properties(${_test} PROPERTIES LABELS "trenchgate-nmos;sdevice;reference"
            TIMEOUT 14400 COST 1200 RESOURCE_LOCK vela_heavy_sim)
        vela_set_windows_msys2_test_path(${_test})
    endforeach()
endif()

option(VELA_ENABLE_TRENCHGATE_IGBT_CI "Register TrenchGateIGBT BVoff and IV sd-sim regressions" OFF)
option(VELA_ENABLE_TRENCHGATE_IGBT_IV_CI "Register only the TrenchGateIGBT IV sd-sim regression" OFF)
if(VELA_ENABLE_TRENCHGATE_IGBT_CI OR VELA_ENABLE_TRENCHGATE_IGBT_IV_CI)
    if(NOT TARGET PkgConfig::UMFPACK)
        message(FATAL_ERROR "TrenchGateIGBT regressions require SuiteSparse UMFPACK")
    endif()
    if(NOT VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12")
        message(FATAL_ERROR "TrenchGateIGBT regressions require VELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12")
    endif()
    set(_igbt_cases iv)
    if(VELA_ENABLE_TRENCHGATE_IGBT_CI)
        list(PREPEND _igbt_cases bv)
    endif()
    foreach(_igbt_case IN LISTS _igbt_cases)
        vela_add_sdevice_rename_check(igbt_${_igbt_case})
        set(_igbt_test trenchgate_igbt_${_igbt_case}_sdevice)
        add_test(NAME ${_igbt_test}
            COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_trenchgate_igbt_ci.py"
                ${_igbt_case} --launcher $<TARGET_FILE:sd-sim>
                --output "${CMAKE_CURRENT_BINARY_DIR}/trenchgate-igbt-reports")
        set_tests_properties(${_igbt_test} PROPERTIES LABELS "trenchgate-igbt;sdevice;reference"
            TIMEOUT 14400 RESOURCE_LOCK vela_heavy_sim)
        if(_igbt_case STREQUAL "iv")
            set_property(TEST ${_igbt_test} PROPERTY COST 1100)
        endif()
        vela_set_windows_msys2_test_path(${_igbt_test})
    endforeach()
endif()

option(VELA_ENABLE_ISOTHERMAL_CI "Register PN, BJT and MOS sd-sim temperature sweeps" OFF)
if(VELA_ENABLE_ISOTHERMAL_CI)
    if(NOT TARGET PkgConfig::UMFPACK OR NOT VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12")
        message(FATAL_ERROR "Isothermal regressions require SuiteSparse UMFPACK and sentaurus_u2022_12 constants")
    endif()
    add_dependencies(sd-sim vela_example_runner)
    foreach(_thermal_case IN ITEMS pn bjt mos)
        add_test(NAME isothermal_${_thermal_case}_sdevice
            COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/isothermal_devices.py"
                ${_thermal_case} --launcher $<TARGET_FILE:sd-sim>
                --output "${CMAKE_CURRENT_BINARY_DIR}/isothermal-reports")
        set_tests_properties(isothermal_${_thermal_case}_sdevice PROPERTIES LABELS "isothermal;sdevice" TIMEOUT 3600)
        vela_set_windows_msys2_test_path(isothermal_${_thermal_case}_sdevice)
        add_test(NAME isothermal_${_thermal_case}_phumob
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/isothermal_devices.py"
                ${_thermal_case} --element-phumob --launcher $<TARGET_FILE:sd-sim>
                --output "${CMAKE_CURRENT_BINARY_DIR}/isothermal-reports")
        set_tests_properties(isothermal_${_thermal_case}_phumob PROPERTIES LABELS "isothermal;sdevice" TIMEOUT 3600)
        vela_set_windows_msys2_test_path(isothermal_${_thermal_case}_phumob)
    endforeach()
    add_test(NAME isothermal_pn_compensated_mesh_sweep
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/isothermal_devices.py"
            pn --pn-mesh-sweep --launcher $<TARGET_FILE:sd-sim>
            --output "${CMAKE_CURRENT_BINARY_DIR}/isothermal-pn-mesh")
    set_tests_properties(isothermal_pn_compensated_mesh_sweep PROPERTIES
        LABELS "isothermal;sdevice" TIMEOUT 600)
    vela_set_windows_msys2_test_path(isothermal_pn_compensated_mesh_sweep)
endif()

option(VELA_ENABLE_MOS_REFERENCE_CI "Register SimpleMOS Id-Vg and Templates LDMOS D5 Id-Vd sd-sim regressions" OFF)
if(VELA_ENABLE_MOS_REFERENCE_CI)
    if(NOT TARGET PkgConfig::UMFPACK)
        message(FATAL_ERROR "MOS reference regressions require SuiteSparse UMFPACK")
    endif()
    if(NOT VELA_PHYSICAL_CONSTANTS_PROFILE STREQUAL "sentaurus_u2022_12")
        message(FATAL_ERROR "MOS reference regressions require VELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12")
    endif()
    add_dependencies(sd-sim vela_example_runner)
    add_test(NAME simplemos_idvg_sdevice
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_mos_sdevice_ci.py"
            simplemos --launcher $<TARGET_FILE:sd-sim> --full-bias-runner $<TARGET_FILE:vela_example_runner>
            --output "${CMAKE_CURRENT_BINARY_DIR}/mos-sdevice-reports")
    add_test(NAME simplemos_density_current_audit
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_mos_sdevice_ci.py"
            simplemos --launcher $<TARGET_FILE:sd-sim> --low-current-runner $<TARGET_FILE:vela_example_runner>
            --compensated-control
            --output "${CMAKE_CURRENT_BINARY_DIR}/mos-sdevice-reports")
    add_test(NAME templates_ldmos_d5_idvd_sdevice
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/scripts/run_mos_sdevice_ci.py"
            templates-ldmos --launcher $<TARGET_FILE:sd-sim>
            --output "${CMAKE_CURRENT_BINARY_DIR}/mos-sdevice-reports")
    set_tests_properties(templates_ldmos_d5_idvd_sdevice PROPERTIES
        PROCESSORS 2 RESOURCE_LOCK vela_heavy_sim)
    foreach(_mos_test IN ITEMS simplemos_idvg_sdevice simplemos_density_current_audit templates_ldmos_d5_idvd_sdevice)
        set_tests_properties(${_mos_test} PROPERTIES LABELS "mos-reference;sdevice;reference" TIMEOUT 14400)
        vela_set_windows_msys2_test_path(${_mos_test})
    endforeach()
endif()

add_test(NAME sdevice_gate_contact_mapping
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sdevice_gate_contact_mapping)
set_tests_properties(sdevice_gate_contact_mapping PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sdevice_gate_contact_mapping)
set_property(TEST sdevice_gate_contact_mapping APPEND PROPERTY
    ENVIRONMENT "VELA_EXAMPLE_RUNNER=$<TARGET_FILE:vela_example_runner>")

add_test(NAME sentaurus_mesh_builder
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_mesh_builder)
set_tests_properties(sentaurus_mesh_builder PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_mesh_builder)
set_property(TEST sentaurus_mesh_builder APPEND PROPERTY ENVIRONMENT
    "VELA_EXAMPLE_RUNNER=$<TARGET_FILE:vela_example_runner>")

add_test(NAME gmsh_python_runtime
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_gmsh_runtime)
set_tests_properties(gmsh_python_runtime PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(gmsh_python_runtime)

add_test(NAME sentaurus_ir_v2_contract
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_ir_v2_contract)
set_tests_properties(sentaurus_ir_v2_contract PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_ir_v2_contract)

add_test(NAME sentaurus_gmsh_m1
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_gmsh_m1)
set_tests_properties(sentaurus_gmsh_m1 PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_gmsh_m1)

add_test(NAME sentaurus_gmsh_m2
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_gmsh_m2)
set_tests_properties(sentaurus_gmsh_m2 PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_gmsh_m2)

add_test(NAME sentaurus_gmsh_m3
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_gmsh_m3)
set_tests_properties(sentaurus_gmsh_m3 PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_gmsh_m3)

add_test(NAME sentaurus_gmsh_m4
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_gmsh_m4)
set_tests_properties(sentaurus_gmsh_m4 PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_gmsh_m4)

add_test(NAME sentaurus_gmsh_m5
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_gmsh_m5)
set_tests_properties(sentaurus_gmsh_m5 PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_gmsh_m5)

add_test(NAME sentaurus_bjt_modeling
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sentaurus_bjt_modeling)
set_tests_properties(sentaurus_bjt_modeling PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_bjt_modeling)

add_test(NAME sentaurus_mos_modeling
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sentaurus_mos_modeling)
set_tests_properties(sentaurus_mos_modeling PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    DEPENDS reference_sde_cases)
vela_set_windows_msys2_test_path(sentaurus_mos_modeling)

add_test(NAME sentaurus_bv_modeling
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sentaurus_bv_modeling)
set_tests_properties(sentaurus_bv_modeling PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    DEPENDS reference_sde_cases)
vela_set_windows_msys2_test_path(sentaurus_bv_modeling)

add_test(NAME ctest_coverage
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_ctest_coverage)
set_tests_properties(ctest_coverage PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(ctest_coverage)

add_test(NAME sde_p6_package
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sde_p6_package)
set_tests_properties(sde_p6_package PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sde_p6_package)

add_test(NAME sde_integral_control
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sde_integral_control)
set_tests_properties(sde_integral_control PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sde_integral_control)

add_test(NAME sde_p6_validation
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sde_p6_validation)
set_tests_properties(sde_p6_validation PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sde_p6_validation)

add_test(NAME reference_sde_cases
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_reference_sde_cases)
set_tests_properties(reference_sde_cases PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} COST 260 FIXTURES_SETUP reference_sde_corpus)
vela_set_windows_msys2_test_path(reference_sde_cases)
set_property(TEST reference_sde_cases APPEND PROPERTY ENVIRONMENT
    "VELA_REFERENCE_SDE_TEST_OUTPUT=${CMAKE_CURRENT_BINARY_DIR}/baseline-corpus")

add_test(NAME sde_sdevice_checks
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_sde_sdevice_checks)
set_tests_properties(sde_sdevice_checks PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} FIXTURES_REQUIRED reference_sde_corpus)
vela_set_windows_msys2_test_path(sde_sdevice_checks)
set_property(TEST sde_sdevice_checks APPEND PROPERTY ENVIRONMENT
    "VELA_REFERENCE_SDE_CASES_DIR=${CMAKE_CURRENT_BINARY_DIR}/baseline-corpus"
    "VELA_SD_SIM=$<TARGET_FILE:sd-sim>")

add_test(NAME sentaurus_reference_workflows
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_sentaurus_contact_overrides
            tests.regression.test_sentaurus_avalanche_replay
            tests.regression.test_sentaurus_avalanche_controls
            tests.regression.test_pn2d_same_mesh_sdevice_vector_export
            tests.regression.test_cell_first_cross_device_validation)
set_tests_properties(sentaurus_reference_workflows PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(sentaurus_reference_workflows)

add_test(NAME bvmethods_stopping_control
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_bvmethods_stopping_control)
set_tests_properties(bvmethods_stopping_control PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(bvmethods_stopping_control)

add_test(NAME pn2d_bv_process_observability_regression
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_pn2d_bv_process_contract
            tests.regression.test_pn2d_bv_process_chain
            tests.regression.test_pn2d_bv_exact_lattice_process
            tests.regression.test_pn2d_bv_newton_observations
            tests.regression.test_pn2d_bv_feedback_state_substitution
            tests.regression.test_pn2d_bv_continuation_schedule_control
            tests.regression.test_pn2d_bv_poisson_qfp_cross_block
            tests.regression.test_pn2d_bv_task7_candidate)
set_tests_properties(pn2d_bv_process_observability_regression PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
vela_set_windows_msys2_test_path(pn2d_bv_process_observability_regression)

add_test(NAME sentaurus_vanoverstraeten_fit_regression
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_sentaurus_vanoverstraeten_fit.py)
if(WIN32)
    vela_windows_msys2_test_env(_vela_vo_fit_env)
    set_tests_properties(sentaurus_vanoverstraeten_fit_regression PROPERTIES
        ENVIRONMENT "VELA_BUILD_DIR=${CMAKE_CURRENT_BINARY_DIR};${_vela_vo_fit_env}")
else()
    set_tests_properties(sentaurus_vanoverstraeten_fit_regression PROPERTIES
        ENVIRONMENT "VELA_BUILD_DIR=${CMAKE_CURRENT_BINARY_DIR}")
endif()

add_test(NAME vanoverstraeten_parameter_sweep_regression
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_vanoverstraeten_parameter_sweep.py)
if(WIN32)
    vela_windows_msys2_test_env(_vela_vo_sweep_env)
    set_tests_properties(vanoverstraeten_parameter_sweep_regression PROPERTIES
        ENVIRONMENT "VELA_BUILD_DIR=${CMAKE_CURRENT_BINARY_DIR};${_vela_vo_sweep_env}")
else()
    set_tests_properties(vanoverstraeten_parameter_sweep_regression PROPERTIES
        ENVIRONMENT "VELA_BUILD_DIR=${CMAKE_CURRENT_BINARY_DIR}")
endif()

add_test(NAME vanoverstraeten_bv_parameter_matrix_regression
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_vanoverstraeten_bv_parameter_matrix.py)
vela_set_windows_msys2_test_path(vanoverstraeten_bv_parameter_matrix_regression)

add_test(NAME vanoverstraeten_A_scale_iic_sweep_regression
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_vanoverstraeten_A_scale_iic_sweep.py)
vela_set_windows_msys2_test_path(vanoverstraeten_A_scale_iic_sweep_regression)

add_test(NAME vanoverstraeten_A_scale_full_bv_matrix_regression
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_vanoverstraeten_A_scale_full_bv_matrix.py)
vela_set_windows_msys2_test_path(vanoverstraeten_A_scale_full_bv_matrix_regression)

add_test(NAME diagnose_pn2d_0v_contact_state
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_diagnose_pn2d_0v_contact_state.py)
vela_set_windows_msys2_test_path(diagnose_pn2d_0v_contact_state)

add_test(NAME diagnose_pn2d_0v_current_balance_newton_failure
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_diagnose_pn2d_0v_current_balance.py)
vela_set_windows_msys2_test_path(diagnose_pn2d_0v_current_balance_newton_failure)

if(VELA_HDF5_TARGET AND VELA_ENABLE_HDF5)
    add_test(NAME sentaurus_sample_integration
        COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_sentaurus_sample_integration.py)
    if(WIN32)
        vela_windows_msys2_test_env(_vela_sample_env)
        set_tests_properties(sentaurus_sample_integration PROPERTIES
            ENVIRONMENT "VELA_BUILD_DIR=${CMAKE_CURRENT_BINARY_DIR};${_vela_sample_env}")
    else()
        set_tests_properties(sentaurus_sample_integration PROPERTIES
            ENVIRONMENT "VELA_BUILD_DIR=${CMAKE_CURRENT_BINARY_DIR}")
    endif()
endif()

# Opt-in SLOT global population step and selected BVMethods policy checks.
add_executable(test_population_step_control tests/test_population_step_control.cpp tests/test_bvmethods_population_newton.cpp)
target_link_libraries(test_population_step_control PRIVATE vela_core Catch2::Catch2WithMain)
vela_catch_discover_tests(test_population_step_control)
add_test(NAME bvmethods_profile_inputs
    COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/test_bvmethods_profile_inputs.py)
vela_set_windows_msys2_test_path(bvmethods_profile_inputs)

add_test(NAME linear_constraint_support
    COMMAND ${Python3_EXECUTABLE} -m unittest
            tests.regression.test_matrix_support)
set_tests_properties(linear_constraint_support PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(linear_constraint_support)

add_test(NAME bvmethods_cmd_profile
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_bvmethods_cmd_profile)
set_tests_properties(bvmethods_cmd_profile PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(bvmethods_cmd_profile)

add_test(NAME bvmethods_precision_reference
    COMMAND ${Python3_EXECUTABLE} -m unittest tests.regression.test_bvmethods_precision_reference)
set_tests_properties(bvmethods_precision_reference PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
vela_set_windows_msys2_test_path(bvmethods_precision_reference)

# Keep this last so that every configure-time registration receives a tier.
include(cmake/CTestTiers.cmake)
