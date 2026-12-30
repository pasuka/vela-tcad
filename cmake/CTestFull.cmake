# Initial cache for release qualification. Use a dedicated build directory.
include("${CMAKE_CURRENT_LIST_DIR}/CTestDaily.cmake")
set(_refs "${CMAKE_CURRENT_LIST_DIR}/../reference_tcad")
# The SLOT initializer uses CACHE defaults, which an existing build can have OFF.
set(VELA_ENABLE_SLOT_LDMOS_CI ON CACHE BOOL "Register SLOT sweeps" FORCE)
set(VELA_ENABLE_SLOT_LDMOS_IDSAT_CI ON CACHE BOOL "Register SLOT IDSAT" FORCE)
include("${_refs}/slot_ldmos_sentaurus2022/ci_u2022_12/EnableSlotFixtures.cmake")
include("${_refs}/sti_ldmos_sentaurus2022/ci_u2022_12/EnableStiFixtures.cmake")
include("${_refs}/trenchgate_nmos_sentaurus2024/ci_v2024_03/EnableTrenchGateNmosFixtures.cmake")
set(VELA_ENABLE_TRENCHGATE_IGBT_CI ON CACHE BOOL "Register both IGBT sweeps" FORCE)
