# Load with cmake -C to select the bundled inputs, including in an existing build.
set(_sti_archive "${CMAKE_CURRENT_LIST_DIR}/sti-ldmos-bv-v1.tar.gz")
file(SHA256 "${_sti_archive}" _sti_sha256)
if(NOT _sti_sha256 STREQUAL "606c7dc3106f2880393cfabdda4476bd32b4dd09a76f911579e4ac0c41bbac77")
    message(FATAL_ERROR "STI LDMOS fixture archive SHA-256 mismatch: ${_sti_archive}")
endif()

set(_sti_fixture_dir "${CMAKE_BINARY_DIR}/sti-ldmos-fixture-v1")
file(MAKE_DIRECTORY "${_sti_fixture_dir}")
file(ARCHIVE_EXTRACT INPUT "${_sti_archive}" DESTINATION "${_sti_fixture_dir}")

# An earlier configure may have cached OFF and an empty or external input path.
set(VELA_ENABLE_STI_LDMOS_BV_CI ON CACHE BOOL "Register STI LDMOS off-state sd-sim regressions" FORCE)
set(VELA_STI_LDMOS_BV_INPUT_DIR "${_sti_fixture_dir}/inputs" CACHE PATH "STI LDMOS BV fixture directory" FORCE)
