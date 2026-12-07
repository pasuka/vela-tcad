# Use as an initial cache file with cmake -C.
set(_slot_archive "${CMAKE_CURRENT_LIST_DIR}/slot-ldmos-dfise-v1.tar.gz")
file(SHA256 "${_slot_archive}" _slot_archive_sha256)
if(NOT _slot_archive_sha256 STREQUAL "ff176836a5599c456bd913d909d5d19c5f34b877f315c354e95414bc989ee672")
    message(FATAL_ERROR "SLOT LDMOS fixture archive SHA-256 mismatch")
endif()

set(_slot_fixture_dir "${CMAKE_BINARY_DIR}/slot-ldmos-fixture-v1")
file(MAKE_DIRECTORY "${_slot_fixture_dir}")
file(ARCHIVE_EXTRACT INPUT "${_slot_archive}" DESTINATION "${_slot_fixture_dir}")
set(_slot_inputs "${_slot_fixture_dir}/inputs")

set(VELA_ENABLE_SLOT_LDMOS_CI ON CACHE BOOL "Enable the SLOT LDMOS device regressions")
set(VELA_ENABLE_SLOT_LDMOS_IDSAT_CI ON CACHE BOOL "Enable the SLOT LDMOS IDSAT regression")
set(VELA_SLOT_LDMOS_BVDS_CMD "${_slot_inputs}/bvds.cmd" CACHE FILEPATH "SLOT BVDS CMD")
set(VELA_SLOT_LDMOS_IDVG_CMD "${_slot_inputs}/idl_des.cmd" CACHE FILEPATH "SLOT IdVg CMD")
set(VELA_SLOT_LDMOS_IDVD_CMD "${_slot_inputs}/run.cmd" CACHE FILEPATH "SLOT IdVd CMD")
set(VELA_SLOT_LDMOS_IDSAT_CMD "${_slot_inputs}/idsat.cmd" CACHE FILEPATH "SLOT IDSAT CMD")
set(VELA_SLOT_LDMOS_IDVD_DEFAULT_PAR "${_slot_inputs}/defaults.par" CACHE FILEPATH "SLOT IdVd defaults")
set(VELA_SLOT_LDMOS_IDSAT_DEFAULT_PAR "${_slot_inputs}/defaults.par" CACHE FILEPATH "SLOT IDSAT defaults")

set(VELA_SLOT_LDMOS_BVDS_PARAMETER_SHA256
    "8f3c94fbca5ac9cd462dadee00549e032466a72bfb02fa092e4d3bac9d2e2919"
    CACHE STRING "SLOT BVDS parameter hash")
set(VELA_SLOT_LDMOS_IDVG_PARAMETER_SHA256
    "1c161bbff2ba9d7e0998da00971e64811a7002a07b343a4ee3cad65fc7b1e4c7"
    CACHE STRING "SLOT IdVg parameter hash")
foreach(_slot_case IN ITEMS BVDS IDVG)
    string(TOLOWER "${_slot_case}" _slot_name)
    set(VELA_SLOT_LDMOS_${_slot_case}_REFERENCE_DECK
        "${_slot_inputs}/binding/${_slot_name}-reference.json" CACHE FILEPATH "SLOT ${_slot_case} reference")
    set(VELA_SLOT_LDMOS_${_slot_case}_DFISE_GRID
        "${_slot_inputs}/mesh/slot_msh.grd" CACHE FILEPATH "SLOT ${_slot_case} shared mesh")
    set(VELA_SLOT_LDMOS_${_slot_case}_POLY_PARAMETERS
        "${_slot_inputs}/binding/poly_band_dos_only.par" CACHE FILEPATH "SLOT ${_slot_case} poly-Si parameters")
    set(VELA_SLOT_LDMOS_${_slot_case}_POLY_SHA256
        "3a42dd401d1bab9019a55a8cc2f0e78cfe31bbe6b3c0512824270f13b3cfae97"
        CACHE STRING "SLOT ${_slot_case} poly-Si parameter hash")
endforeach()
