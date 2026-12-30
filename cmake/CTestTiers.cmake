# Catch discovery adds tests later and labels them in vela_catch_discover_tests.
# These registrations run native suites directly or check short end-to-end paths.
set(_vela_smoke
    state_archive_contract newton_trend_stop nonlocalpath_n1_contract
    nonlocalpath_n2_geometry nonlocalpath_n3_phonon nonlocalpath_n4_source
    poisson extended80_region_physics dd device_stability dc_sweep
    dc_sweep_output_contract vtu_writer pseudo_arclength coupled_load_line
    electric_field_diagnostics boundary schottky interface sentaurus_tdr
    ctest_coverage gmsh_python_runtime pn2d_config_templates sdevice_cmd_parser
    sdevice_contracts sdevice_e2e_gates sdevice_vela_launcher
    pn2d_ci_stage pn2d_ci_0v bvmethods_ci_stage bvmethods_ci_ABA_poisson
    sdevice_solver_switch_gate_contacts_pardiso_mkl
    sdevice_solver_switch_gate_contacts_umfpack
    sdevice_solver_switch_gate_contacts_sparselu)

# Include all steps of the STI fixture chain and the BVoff rename check.
get_property(_vela_tests DIRECTORY PROPERTY TESTS)
foreach(_test IN LISTS _vela_tests)
    get_property(_labels TEST "${_test}" PROPERTY LABELS)
    if(_test IN_LIST _vela_smoke)
        set(_tier smoke)
    elseif("sti_ldmos_bv" IN_LIST _labels OR "slot-ldmos" IN_LIST _labels
           OR "trenchgate-nmos" IN_LIST _labels
           OR _test STREQUAL "templates_ldmos_d5_idvd_sdevice"
           OR _test STREQUAL "trenchgate_igbt_bv_sdevice"
           OR _test STREQUAL "sdevice_rename_igbt_bv")
        set(_tier full)
    else()
        # New integration regressions participate in daily CI by default.
        set(_tier standard)
    endif()
    set_property(TEST "${_test}" APPEND PROPERTY LABELS "${_tier}")
endforeach()
