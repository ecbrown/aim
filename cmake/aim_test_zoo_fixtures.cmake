# Copyright (C) 2026 Eric C. Brown

set(_aim_test_zoo_cases "${CMAKE_CURRENT_BINARY_DIR}/zoo/aim/tests")
set(_aim_test_zoo_h2 "${_aim_test_zoo_cases}/c_example_h2_bie")
set(_aim_test_zoo_water "${_aim_test_zoo_cases}/c_basins_h2o")
set(_aim_test_zoo_response "${_aim_test_zoo_cases}/c_response_si")
set(_aim_test_zoo_water_input "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/h2o_rhf_631gs.wfx")
set(_aim_test_zoo_viewer "${CMAKE_CURRENT_SOURCE_DIR}/docs/zoo-viewer.html")

add_custom_command(OUTPUT "${_aim_test_zoo_h2}/input.wfx"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_aim_test_zoo_h2}"
  COMMAND $<TARGET_FILE:example_h2_bie_c> --fixture-wfx "${_aim_test_zoo_h2}/input.wfx"
  DEPENDS example_h2_bie_c
  VERBATIM)

add_custom_command(OUTPUT "${_aim_test_zoo_water}/input.wfx"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_aim_test_zoo_water}"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_aim_test_zoo_water_input}" "${_aim_test_zoo_water}/input.wfx"
  DEPENDS "${_aim_test_zoo_water_input}"
  VERBATIM)

add_custom_command(OUTPUT "${_aim_test_zoo_response}/input.wfx"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_aim_test_zoo_response}"
  COMMAND $<TARGET_FILE:test_response_si_c> --fixture-wfx "${_aim_test_zoo_response}/input.wfx"
  DEPENDS test_response_si_c
  VERBATIM)

set(_aim_test_zoo_fixture_outputs)
set(_aim_test_zoo_title_c_example_h2_bie "H2+ two-Gaussian trial state")
set(_aim_test_zoo_title_c_basins_h2o "Water RHF/6-31G*")
set(_aim_test_zoo_title_c_response_si "Water RHF GIAO current-response reference")
foreach(_case_dir IN ITEMS "${_aim_test_zoo_h2}" "${_aim_test_zoo_water}" "${_aim_test_zoo_response}")
  get_filename_component(_case_name "${_case_dir}" NAME)
  set(_scene_title "${_aim_test_zoo_title_${_case_name}}")
  set(_topology "${_case_dir}/topology.aimh5")
  set(_graph "${_case_dir}/molecular-graph.svg")
  set(_scene "${_case_dir}/scene.json")
  set(_viewer "${_case_dir}/zoo-viewer.html")
  add_custom_command(OUTPUT "${_topology}" "${_graph}" "${_scene}"
    COMMAND "${CMAKE_COMMAND}" -E rm -f "${_topology}"
    COMMAND $<TARGET_FILE:aim_cli> convert "${_case_dir}/input.wfx" "${_topology}"
    COMMAND "${CMAKE_COMMAND}" -E env
            "AIM_TEST_THREAD_COUNT=${AIM_TEST_THREAD_COUNT}"
            "OMP_NUM_THREADS=${AIM_TEST_THREAD_COUNT}"
            "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1" "BLIS_NUM_THREADS=1" "VECLIB_MAXIMUM_THREADS=1"
            $<TARGET_FILE:aim_cli> graph "${_topology}" --cpus "${AIM_TEST_THREAD_COUNT}"
    COMMAND "${CMAKE_COMMAND}" -E env
            "AIM_TEST_THREAD_COUNT=${AIM_TEST_THREAD_COUNT}"
            "OMP_NUM_THREADS=${AIM_TEST_THREAD_COUNT}"
            "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1" "BLIS_NUM_THREADS=1" "VECLIB_MAXIMUM_THREADS=1"
            $<TARGET_FILE:aim_cli> scene "${_topology}" --scene-layers 127
            --threads "${AIM_TEST_THREAD_COUNT}" --title "${_scene_title}"
            --format svg --out "${_graph}"
            --format json --out "${_scene}"
    DEPENDS aim_cli "${_case_dir}/input.wfx"
    VERBATIM)
  add_custom_command(OUTPUT "${_viewer}"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${_case_dir}"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_aim_test_zoo_viewer}" "${_viewer}"
    DEPENDS "${_aim_test_zoo_viewer}"
    VERBATIM)
  list(APPEND _aim_test_zoo_fixture_outputs "${_topology}" "${_graph}" "${_scene}"
       "${_viewer}" "${_case_dir}/input.wfx")
endforeach()

add_custom_target(aim_test_zoo_fixtures DEPENDS ${_aim_test_zoo_fixture_outputs})
