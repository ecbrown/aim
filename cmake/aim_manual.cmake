# Copyright (C) 2026 Eric C. Brown
find_program(AIM_ASCIIDOCTOR asciidoctor REQUIRED)
find_program(AIM_PANDOC pandoc REQUIRED)
find_program(AIM_PDFTOCAIRO pdftocairo REQUIRED)
find_program(AIM_CONTEXT context)
find_program(AIM_RSVG_CONVERT rsvg-convert)
execute_process(COMMAND "${AIM_PANDOC}" --help OUTPUT_VARIABLE _pandoc_options
                COMMAND_ERROR_IS_FATAL ANY)
if(_pandoc_options MATCHES "--math-method=")
  set(_mathml_flag --math-method=mathml)
else()
  set(_mathml_flag --mathml)
endif()

set(AIM_MANUAL_TEX_ENGINE AUTO CACHE STRING "Manual TeX engine (AUTO, lualatex, xelatex, or pdflatex)")
set_property(CACHE AIM_MANUAL_TEX_ENGINE PROPERTY STRINGS AUTO lualatex xelatex pdflatex)
if(AIM_MANUAL_TEX_ENGINE STREQUAL "AUTO")
  find_program(AIM_MANUAL_LATEX NAMES lualatex xelatex pdflatex REQUIRED)
elseif(AIM_MANUAL_TEX_ENGINE MATCHES "^(lua|xe|pdf)latex$")
  find_program(AIM_MANUAL_${AIM_MANUAL_TEX_ENGINE} "${AIM_MANUAL_TEX_ENGINE}" REQUIRED)
  set(AIM_MANUAL_LATEX "${AIM_MANUAL_${AIM_MANUAL_TEX_ENGINE}}")
else()
  message(FATAL_ERROR "AIM_MANUAL_TEX_ENGINE must be AUTO, lualatex, xelatex, or pdflatex")
endif()

set(_manual "${CMAKE_CURRENT_SOURCE_DIR}/manual")
set(_out "${CMAKE_CURRENT_BINARY_DIR}/manual")
set(_figures "${_out}/figures")
set(_font_setup "${_manual}/fonts.tex")
set(_latex_code "${_manual}/latex-code.lua")
set(_engine_record "${_out}/tex-engine.txt")
set(_version_record "${_out}/version.txt")
file(MAKE_DIRECTORY "${_figures}")
file(GENERATE OUTPUT "${_engine_record}" CONTENT "${AIM_MANUAL_LATEX}\n")
file(GENERATE OUTPUT "${_version_record}" CONTENT "${PROJECT_VERSION}\n")

set(_tex_flags -halt-on-error -interaction=nonstopmode -file-line-error)
function(aim_manual_figure name)
  set(source "${_manual}/figures/${name}.tex")
  set(pdf "${_figures}/${name}.pdf")
  set(svg "${_figures}/${name}.svg")
  add_custom_command(
    OUTPUT "${pdf}"
    COMMAND "${AIM_MANUAL_LATEX}" ${_tex_flags} "-output-directory=${_figures}" "${source}"
    DEPENDS "${source}" "${_font_setup}" "${_engine_record}" "${AIM_MANUAL_LATEX}" ${ARGN}
    WORKING_DIRECTORY "${_manual}/figures"
    COMMENT "Typesetting TikZ figure ${name}"
    VERBATIM)
  add_custom_command(
    OUTPUT "${svg}"
    COMMAND "${AIM_PDFTOCAIRO}" -svg "${pdf}" "${svg}"
    DEPENDS "${pdf}" "${AIM_PDFTOCAIRO}"
    COMMENT "Converting TikZ figure ${name} to SVG"
    VERBATIM)
  set(_figure_pdfs ${_figure_pdfs} "${pdf}" PARENT_SCOPE)
  set(_figure_svgs ${_figure_svgs} "${svg}" PARENT_SCOPE)
endfunction()
aim_manual_figure(library-workflow)
aim_manual_figure(point-types)
aim_manual_figure(density-floor)
aim_manual_figure(basin-flow)
aim_manual_figure(basin-flow-symmetric "${_manual}/figures/basin-flow.tex")
aim_manual_figure(projective-primitives)
aim_manual_figure(moving-surface)
aim_manual_figure(launch-radii)
aim_manual_figure(selector-watershed)
aim_manual_figure(three-fields)
aim_manual_figure(lchem-regime-grid)
aim_manual_figure(schrodinger-vs-dirac-h2p-hdp)
aim_manual_figure(gasscf-basin-projection)
aim_manual_figure(ias-side-on-situations)
aim_manual_figure(ias-flux)
aim_manual_figure(hydrogen-kinetic-representatives)
aim_manual_figure(polyhedral-symmetry)
aim_manual_figure(clamped-marginal-joint-coordinates)
aim_manual_figure(tetrahedron-versus-triangle)
aim_manual_figure(near-degenerate-topology)
aim_manual_figure(stiff-gradient-ascent)
aim_manual_figure(adaptive-ray-cubature)
aim_manual_figure(bader-variation-classes)
aim_manual_figure(full-symmetry-action)
aim_manual_figure(joint-newton-blocks)

# Pure C17 provenance & QC appendix/guide generator (no stale values policy)
# Match CTest replay: manual calculations own the configured OpenMP pool while
# nested BLAS stays serial, avoiding a second thread pool and fixing reduction order.
set(_manual_math_env "AIM_TEST_THREAD_COUNT=${AIM_TEST_THREAD_COUNT}"
                     "OPENBLAS_NUM_THREADS=1" "OMP_NUM_THREADS=${AIM_TEST_THREAD_COUNT}"
                     "MKL_NUM_THREADS=1" "BLIS_NUM_THREADS=1" "VECLIB_MAXIMUM_THREADS=1")
set(_prov_dir "${_out}/generated")
set(_guides_dir "${_out}/programs")
set(_prov_json "${_prov_dir}/provenance.json")
set(_prov_tables "${_prov_dir}/provenance-tables.adoc")
set(_qc_appendices "${_prov_dir}/qc-appendices.adoc")
set(_cli_params "${_prov_dir}/cli-parameters.adoc")
add_executable(aim_manual_gen EXCLUDE_FROM_ALL "${_manual}/aim_manual_gen.c")
target_link_libraries(aim_manual_gen PRIVATE aim)
target_include_directories(aim_manual_gen PRIVATE "${_manual}")
aim_apply_c_flags(aim_manual_gen FALSE)

set(_qc_programs_file "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_qc_programs.cmake")
file(STRINGS "${_qc_programs_file}" _registrations REGEX "^aim_register_qc_program[(]")
foreach(_line IN LISTS _registrations)
  if(NOT _line MATCHES "^aim_register_qc_program[(]AIM_QC_[A-Z0-9_]+[ 	]+\"([a-z0-9_]+)\"")
    message(FATAL_ERROR "Cannot identify program guide for ${_line}")
  endif()
  list(APPEND _guide_sources "${_guides_dir}/aim-${CMAKE_MATCH_1}.adoc")
  list(APPEND _guide_drafts "${_out}/draft/programs/aim-${CMAKE_MATCH_1}.adoc")
endforeach()
set(_scenes "${_prov_dir}/h2-scene.svg" "${_prov_dir}/h2o-scene.svg"
            "${_prov_dir}/h2o-scene.u3d" "${_prov_dir}/scenes.js")

foreach(_artifact IN ITEMS provenance.json provenance-tables.adoc qc-appendices.adoc cli-parameters.adoc
                           h2-scene.svg h2o-scene.svg h2o-scene.u3d scenes.js)
  list(APPEND _draft_artifacts "${_out}/draft/generated/${_artifact}")
endforeach()
add_custom_command(
  OUTPUT "${_prov_json}" "${_prov_tables}" "${_qc_appendices}" "${_cli_params}"
         ${_guide_sources} ${_scenes}
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_guides_dir}" "${_prov_dir}"
          "${_out}/draft/programs" "${_out}/draft/generated"
  COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_manual_gen>" "${CMAKE_CURRENT_SOURCE_DIR}" "${_out}/draft"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different ${_draft_artifacts} "${_prov_dir}/"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different ${_guide_drafts} "${_guides_dir}/"
  DEPENDS aim aim_manual_gen "${CMAKE_CURRENT_SOURCE_DIR}/cmake/aim_qc_programs.cmake"
          "${CMAKE_CURRENT_SOURCE_DIR}/schemas/selectors.json"
          "${CMAKE_CURRENT_SOURCE_DIR}/include/aim.h"
          "${CMAKE_CURRENT_SOURCE_DIR}/include/aim/params.h"
  COMMENT "Computing live C17 benchmarks, scenes, provenance, & QC appendices/guides"
  VERBATIM)
add_custom_target(aim_manual_provenance_gen DEPENDS "${_prov_json}" "${_prov_tables}" "${_qc_appendices}" "${_cli_params}")
set(_source_manifest "${_prov_dir}/source-sha256.txt")
set(_source_note "${_prov_dir}/source-provenance.adoc")
set(_artifact_script "${CMAKE_CURRENT_LIST_DIR}/aim_manual_artifacts.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/aim_manual_source_paths.cmake")
aim_manual_source_paths(_locked_sources "${CMAKE_CURRENT_SOURCE_DIR}" CONFIGURE_DEPENDS)
list(TRANSFORM _locked_sources PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/")
file(GLOB_RECURSE _locked_test_sources CONFIGURE_DEPENDS LIST_DIRECTORIES FALSE
     "${CMAKE_CURRENT_SOURCE_DIR}/tests/*.c"
     "${CMAKE_CURRENT_SOURCE_DIR}/tests/*.h"
     "${CMAKE_CURRENT_SOURCE_DIR}/tests/cmake/*.cmake"
     "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/*"
     "${CMAKE_CURRENT_SOURCE_DIR}/examples/*.c"
     "${CMAKE_CURRENT_SOURCE_DIR}/examples/*.h")
set(_source_args "-DGEN=$<TARGET_FILE:aim_manual_gen>" "-DROOT=${CMAKE_CURRENT_SOURCE_DIR}"
                 "-DOUTPUT=${_prov_dir}" -DSOURCE_LOCK=ON)
add_custom_command(OUTPUT "${_source_manifest}" "${_source_note}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_prov_dir}"
  COMMAND "${CMAKE_COMMAND}" ${_source_args} -P "${_artifact_script}"
  DEPENDS aim_manual_gen ${_locked_sources} VERBATIM)
add_custom_target(aim_manual_source_lock DEPENDS "${_source_manifest}" "${_source_note}")
add_dependencies(aim_manual_provenance_gen aim_manual_source_lock)
add_test(NAME manual_source_lock_verify COMMAND "${CMAKE_COMMAND}" ${_source_args}
         -DVERIFY=ON -P "${_artifact_script}")

set(_series_table "${_prov_dir}/series-tables.adoc")
set(_series_data "${_prov_dir}/series-data.tsv")
set(AIM_EXTERNAL_STORE_DIR "$ENV{AIM_EXTERNAL_STORE_DIR}" CACHE PATH "Archive containing native QC inputs and outputs")
set(_default_neo "")
if(AIM_EXTERNAL_STORE_DIR AND EXISTS "${AIM_EXTERNAL_STORE_DIR}/zoo/neo_compare/results.json")
  set(_default_neo "${AIM_EXTERNAL_STORE_DIR}/zoo/neo_compare/results.json")
endif()
set(AIM_MANUAL_NEO_RESULTS "${_default_neo}" CACHE FILEPATH "Native four-code comparison receipt")
set(_neo_table "${_prov_dir}/neo-comparison.adoc")
set(_neo_script "${CMAKE_CURRENT_LIST_DIR}/aim_manual_neo.cmake")
set(_neo_args "-DGEN=$<TARGET_FILE:aim_manual_gen>" "-DRESULTS=${AIM_MANUAL_NEO_RESULTS}" "-DOUTPUT=${_neo_table}")
add_custom_command(OUTPUT "${_neo_table}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_prov_dir}"
  COMMAND "${CMAKE_COMMAND}" ${_neo_args} -P "${_neo_script}"
  DEPENDS aim_manual_gen "${_neo_script}" ${AIM_MANUAL_NEO_RESULTS} VERBATIM)
add_custom_command(OUTPUT "${_series_table}" "${_series_data}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_prov_dir}"
  COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_manual_gen>" --series "${_prov_dir}"
  DEPENDS aim aim_manual_gen
  COMMENT "Computing H2+ and HD+ series records" VERBATIM)
set(_api "${_out}/public-api.adoc")
set(_header "${CMAKE_CURRENT_BINARY_DIR}/hosted/aim.h")
add_custom_command(
  OUTPUT "${_api}"
  COMMAND "$<TARGET_FILE:aim_manual_gen>" --api-excerpt "${_header}" "${_api}"
  DEPENDS aim_manual_gen aim_hosted_bundle "${_header}"
  COMMENT "Extracting documented C ABI signatures"
  VERBATIM)

set(AIM_MANUAL_CTEST_RECEIPTS "" CACHE STRING
    "Semicolon-separated optional CTest JUnit receipts (diagnostic unless source-bound)")
set(AIM_MANUAL_CTEST_SIGNOFF_RECEIPTS "" CACHE STRING
    "Semicolon-separated source-bound CTest signoff sidecars matching the supplied JUnit receipts")
option(AIM_MANUAL_REQUIRE_CTEST_SIGNOFF
       "Require a complete, passing, current, serial all-tests CTest receipt for the manual target" OFF)
if(AIM_MANUAL_REQUIRE_CTEST_SIGNOFF)
  if(NOT AIM_MANUAL_CTEST_RECEIPTS OR NOT AIM_MANUAL_CTEST_SIGNOFF_RECEIPTS)
    message(FATAL_ERROR
      "AIM_MANUAL_REQUIRE_CTEST_SIGNOFF needs explicit AIM_MANUAL_CTEST_RECEIPTS and AIM_MANUAL_CTEST_SIGNOFF_RECEIPTS")
  endif()
  foreach(_receipt IN LISTS AIM_MANUAL_CTEST_RECEIPTS AIM_MANUAL_CTEST_SIGNOFF_RECEIPTS)
    if(NOT EXISTS "${_receipt}")
      message(FATAL_ERROR "AIM manual CTest signoff input does not exist: ${_receipt}")
    endif()
  endforeach()
endif()
set(_test_zoo_root "${CMAKE_CURRENT_BINARY_DIR}/zoo/aim/tests")
set(_test_inventory_json "${_test_zoo_root}/ctest-inventory.json")
set(_test_inventory_adoc "${_prov_dir}/test-inventory.adoc")
set(_test_zoo_index_adoc "${_test_zoo_root}/index.adoc")
set(_test_zoo_index "${_test_zoo_root}/index.html")
set(_test_zoo_manifest "${_test_zoo_root}/manifest.json")
set(_test_zoo_sums "${_test_zoo_root}/SHA256SUMS")
set(_test_zoo_script "${CMAKE_CURRENT_LIST_DIR}/aim_manual_ctest.cmake")
set(_test_zoo_args
    "-DGEN=$<TARGET_FILE:aim_manual_gen>"
    "-DCTEST=${CMAKE_CTEST_COMMAND}"
    "-DCTEST_DIR=${CMAKE_CURRENT_BINARY_DIR}"
    "-DSOURCE_MANIFEST=${_source_manifest}"
    "-DOUTPUT_ADOC=${_test_inventory_adoc}"
    "-DOUTPUT_DIR=${_prov_dir}"
    "-DZOO_ROOT=${_test_zoo_root}"
    "-DASCIIDOCTOR=${AIM_ASCIIDOCTOR}")
set(_receipt_index 0)
foreach(_receipt IN LISTS AIM_MANUAL_CTEST_RECEIPTS)
  list(APPEND _test_zoo_args "-DRECEIPT_${_receipt_index}=${_receipt}")
  math(EXPR _receipt_index "${_receipt_index} + 1")
endforeach()
list(APPEND _test_zoo_args "-DRECEIPT_COUNT=${_receipt_index}")
set(_signoff_index 0)
foreach(_signoff IN LISTS AIM_MANUAL_CTEST_SIGNOFF_RECEIPTS)
  list(APPEND _test_zoo_args "-DSIGNOFF_${_signoff_index}=${_signoff}")
  math(EXPR _signoff_index "${_signoff_index} + 1")
endforeach()
list(APPEND _test_zoo_args "-DSIGNOFF_COUNT=${_signoff_index}")
if(AIM_MANUAL_REQUIRE_CTEST_SIGNOFF)
  list(APPEND _test_zoo_args -DREQUIRE_SIGNOFF=ON)
endif()
set(_test_zoo_fixture_dependency)
if(TARGET aim_test_zoo_fixtures)
  list(APPEND _test_zoo_fixture_dependency aim_test_zoo_fixtures)
endif()
add_custom_command(
  OUTPUT "${_test_inventory_json}" "${_test_inventory_adoc}" "${_test_zoo_index_adoc}" "${_test_zoo_index}"
         "${_test_zoo_manifest}" "${_test_zoo_sums}"
  COMMAND "${CMAKE_COMMAND}" ${_test_zoo_args} -P "${_test_zoo_script}"
  DEPENDS aim_manual_gen aim_manual_source_lock "${_source_manifest}"
          "${_test_zoo_script}" "${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt"
          "${CMAKE_CURRENT_BINARY_DIR}/CTestTestfile.cmake"
          ${_locked_test_sources} ${AIM_MANUAL_CTEST_RECEIPTS} ${AIM_MANUAL_CTEST_SIGNOFF_RECEIPTS}
          ${_test_zoo_fixture_dependency}
  COMMENT "Generating source-bound CTest inventory and local AIM test Zoo"
  VERBATIM)
add_custom_target(aim_manual_test_zoo DEPENDS "${_test_inventory_json}" "${_test_inventory_adoc}"
                  "${_test_zoo_index_adoc}" "${_test_zoo_index}" "${_test_zoo_manifest}" "${_test_zoo_sums}")

add_executable(aim_check_equations EXCLUDE_FROM_ALL "${_manual}/aim_check_equations.c")
aim_apply_c_flags(aim_check_equations FALSE)

set(_docbook "${_out}/aim-manual.xml")
set(_example "${_manual}/examples/critical_points.c")
set(_example_jet "${_manual}/examples/density_jet.c")
set(_manual_sources "${_manual}/index.adoc" "${_manual}/first-principles.adoc"
    "${_manual}/spacetime.adoc" "${_manual}/regional-energies.adoc" "${_manual}/alternative-selectors.adoc" "${_manual}/theory-stamp.adoc" "${_manual}/theory-census.adoc" "${_manual}/theory-census-grid.adoc" "${_manual}/symbols.adoc"
    "${_manual}/numerical-methods.adoc" "${_manual}/full-symmetry-theory.adoc" "${_manual}/native-analytic-qc.adoc" "${_manual}/aim-tests.adoc" "${_test_inventory_adoc}" "${_neo_table}" "${_series_table}"
    "${_prov_tables}" "${_qc_appendices}" "${_cli_params}")
if(AIM_HDF5_FOUND)
  set(_quickstart_dir "${_out}/quickstart-water")
  set(_quickstart_input "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/h2o_rhf_631gs.wfx")
  set(_quickstart_table "${_prov_dir}/quickstart-water.adoc")
  add_custom_command(
    OUTPUT "${_quickstart_table}" "${_quickstart_dir}/h2o.aimh5" "${_quickstart_dir}/h2o.wfx"
           "${_quickstart_dir}/h2o.json" "${_quickstart_dir}/h2o.svg"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${_quickstart_dir}" "${_prov_dir}"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_quickstart_input}" "${_quickstart_dir}/h2o.wfx"
    COMMAND "${CMAKE_COMMAND}" -E rm -f "${_quickstart_dir}/h2o.aimh5"
    COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_cli>" run
            "${_quickstart_dir}/h2o.wfx" --out-h5 "${_quickstart_dir}/h2o.aimh5"
            --bie off --ints 0 --json "${_quickstart_dir}/h2o.json" --cpus "${AIM_TEST_THREAD_COUNT}"
    COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_cli>" verify --audit
            --threads "${AIM_TEST_THREAD_COUNT}" "${_quickstart_dir}/h2o.aimh5"
    COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_cli>" scene
            "${_quickstart_dir}/h2o.aimh5" --format svg --threads "${AIM_TEST_THREAD_COUNT}"
            --out "${_quickstart_dir}/h2o.svg" --title "Water RHF/6-31G*"
    COMMAND "$<TARGET_FILE:aim_manual_gen>" --water-quickstart "${_quickstart_dir}/h2o.wfx"
            "${_quickstart_dir}/h2o.aimh5" "${_quickstart_table}"
    DEPENDS aim_cli aim_manual_gen "${_quickstart_input}"
    COMMENT "Replaying the water quick start and generating its result table"
    VERBATIM)
  add_custom_target(aim_manual_quickstart DEPENDS "${_quickstart_table}")
  set(_quickstart_attribute --attribute "aim-water-quickstart=${_quickstart_table}")
  list(APPEND _manual_sources "${_quickstart_table}")
endif()
set(_test_graph_attribute)
set(_site_basin_svg "${CMAKE_CURRENT_SOURCE_DIR}/docs/assets/h2o-basin-plane.svg")
set(_site_static_assets
    "${CMAKE_CURRENT_SOURCE_DIR}/docs/assets/gallery-visual-provenance.json"
    "${CMAKE_CURRENT_SOURCE_DIR}/docs/assets/o2-symmetry-plane.svg"
    "${CMAKE_CURRENT_SOURCE_DIR}/docs/assets/tetrahedrane-saddle.svg")
if(AIM_RSVG_CONVERT)
  set(_test_graph_svg "${_figures}/h2o-test-graph.svg")
  set(_test_graph_pdf "${_figures}/h2o-test-graph.pdf")
  set(_test_graph_input "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/h2o_rhf_631gs.wfx")
  add_custom_command(
    OUTPUT "${_test_graph_svg}" "${_test_graph_pdf}"
    COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_gallery_gen>"
            --water-basins "${_test_graph_input}" "${_test_graph_svg}"
    COMMAND "${AIM_RSVG_CONVERT}" -f pdf -o "${_test_graph_pdf}" "${_test_graph_svg}"
    DEPENDS aim_gallery_gen "${_test_graph_input}" "${AIM_RSVG_CONVERT}"
    COMMENT "Tracing the water basin boundaries and gradient paths for the manual"
    VERBATIM)
  list(APPEND _figure_svgs "${_test_graph_svg}")
  list(APPEND _figure_pdfs "${_test_graph_pdf}")
  list(APPEND _test_graph_dependencies "${_test_graph_svg}" "${_test_graph_pdf}")
  set(_water_contour_svg "${_figures}/h2o-contour-basins.svg")
  set(_water_contour_pdf "${_figures}/h2o-contour-basins.pdf")
  add_custom_command(
    OUTPUT "${_water_contour_svg}" "${_water_contour_pdf}"
    COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_gallery_gen>"
            --water-contour-basins "${_test_graph_input}" "${_water_contour_svg}"
    COMMAND "${AIM_RSVG_CONVERT}" -f pdf -o "${_water_contour_pdf}" "${_water_contour_svg}"
    DEPENDS aim_gallery_gen "${_test_graph_input}" "${AIM_RSVG_CONVERT}"
    COMMENT "Tracing density contours on the water molecular plane"
    VERBATIM)
  list(APPEND _figure_svgs "${_water_contour_svg}")
  list(APPEND _figure_pdfs "${_water_contour_pdf}")
  list(APPEND _test_graph_dependencies "${_water_contour_svg}" "${_water_contour_pdf}")
  set(_water_contour_attribute_option --attribute "aim-water-contour=figures/h2o-contour-basins.pdf")
  set(_test_graph_attribute "figures/h2o-test-graph.pdf")
  set(_test_graph_attribute_option --attribute "aim-test-graph=${_test_graph_attribute}")
  set(_site_basin_svg "${_test_graph_svg}")
endif()
if(AIM_RSVG_CONVERT)
  set(_h4_event_graph_source "${_manual}/figures/h4-spacetime-events.svg")
  set(_h4_event_graph_svg "${_figures}/h4-spacetime-events.svg")
  set(_h4_event_graph_pdf "${_figures}/h4-spacetime-events.pdf")
  add_custom_command(
    OUTPUT "${_h4_event_graph_svg}" "${_h4_event_graph_pdf}"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_h4_event_graph_source}" "${_h4_event_graph_svg}"
    COMMAND "${AIM_RSVG_CONVERT}" -f pdf -o "${_h4_event_graph_pdf}" "${_h4_event_graph_svg}"
    DEPENDS "${_h4_event_graph_source}" "${AIM_RSVG_CONVERT}"
    COMMENT "Staging the source-bound H4 spatial and spacetime event graph"
    VERBATIM)
  list(APPEND _figure_svgs "${_h4_event_graph_svg}")
  list(APPEND _figure_pdfs "${_h4_event_graph_pdf}")
  list(APPEND _test_graph_dependencies "${_h4_event_graph_svg}" "${_h4_event_graph_pdf}")
  set(_h4_event_graph_attribute_option --attribute "aim-h4-spacetime-graph=figures/h4-spacetime-events.pdf")
endif()
find_program(AIM_KPSEWHICH kpsewhich)
find_program(AIM_QPDF qpdf)
set(_aim_live_pdf_enabled FALSE)
if(AIM_KPSEWHICH AND AIM_HDF5_FOUND AND AIM_RSVG_CONVERT AND AIM_MANUAL_LATEX MATCHES "lualatex$")
  execute_process(COMMAND "${AIM_KPSEWHICH}" pdfbase.sty
    RESULT_VARIABLE _pdfbase_status OUTPUT_QUIET ERROR_QUIET)
  if(_pdfbase_status EQUAL 0)
    set(_aim_live_pdf_enabled TRUE)
  endif()
endif()
if(AIM_HDF5_FOUND AND AIM_RSVG_CONVERT)
  set(_water_view_dir "${_figures}/h2o-scene")
  set(_water_scene_json "${_water_view_dir}/scene.json")
  set(_water_scene_viewer "${_water_view_dir}/viewer.html")
  set(_water_view_index "${_water_view_dir}/index.html")
  set(_water_view_template "${_manual}/water-scene.html")
  set(_scene_viewer_template "${CMAKE_CURRENT_SOURCE_DIR}/docs/zoo-viewer.html")
  set(_scene_viewer_script "${CMAKE_CURRENT_LIST_DIR}/aim_manual_scene_viewer.cmake")
  set(_live_model "${_figures}/h2o-live-graph.u3d")
  if(_aim_live_pdf_enabled)
    add_custom_command(OUTPUT "${_water_scene_json}" "${_live_model}" "${_water_scene_viewer}" "${_water_view_index}"
      COMMAND "${CMAKE_COMMAND}" -E make_directory "${_water_view_dir}"
      COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_cli>"
              scene "${_quickstart_dir}/h2o.aimh5" --scene-layers 255
              --threads "${AIM_TEST_THREAD_COUNT}" --title "Water RHF/6-31G*"
              --format json --out "${_water_scene_json}"
              --format u3d --out "${_live_model}"
      COMMAND "${CMAKE_COMMAND}" "-DVIEWER=${_scene_viewer_template}" "-DSCENE=${_water_scene_json}"
              "-DOUTPUT=${_water_scene_viewer}" -P "${_scene_viewer_script}"
      COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_water_view_template}" "${_water_view_index}"
      DEPENDS aim_cli "${_quickstart_dir}/h2o.aimh5" "${_water_view_template}"
              "${_scene_viewer_template}" "${_scene_viewer_script}"
      COMMENT "Building the offline interactive water scene and U3D model from the quick-start state"
      VERBATIM)
  else()
    add_custom_command(OUTPUT "${_water_scene_json}" "${_water_scene_viewer}" "${_water_view_index}"
      COMMAND "${CMAKE_COMMAND}" -E make_directory "${_water_view_dir}"
      COMMAND "${CMAKE_COMMAND}" -E env ${_manual_math_env} "$<TARGET_FILE:aim_cli>"
              scene "${_quickstart_dir}/h2o.aimh5" --format json --scene-layers 255
              --threads "${AIM_TEST_THREAD_COUNT}" --title "Water RHF/6-31G*"
              --out "${_water_scene_json}"
      COMMAND "${CMAKE_COMMAND}" "-DVIEWER=${_scene_viewer_template}" "-DSCENE=${_water_scene_json}"
              "-DOUTPUT=${_water_scene_viewer}" -P "${_scene_viewer_script}"
      COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_water_view_template}" "${_water_view_index}"
      DEPENDS aim_cli "${_quickstart_dir}/h2o.aimh5" "${_water_view_template}"
              "${_scene_viewer_template}" "${_scene_viewer_script}"
      COMMENT "Building the offline interactive water scene from the quick-start state"
      VERBATIM)
  endif()
  add_custom_target(aim_manual_water_scene DEPENDS "${_water_scene_json}" "${_water_scene_viewer}"
                    "${_water_view_index}" "${_water_contour_svg}")
  set(_water_view_attribute --attribute "aim-water-live-viewer=figures/h2o-scene/index.html")
endif()
if(AIM_HDF5_FOUND AND AIM_RSVG_CONVERT)
  list(APPEND _quickstart_attribute --attribute "aim-quickstart-graph=figures/h2o-test-graph.pdf")
endif()
add_custom_command(
  OUTPUT "${_docbook}"
  COMMAND "${AIM_ASCIIDOCTOR}" --backend docbook5 --failure-level WARN
          --attribute "aim-version=${PROJECT_VERSION}" --attribute "aim-api-reference=${_api}"
          --attribute "aim-test-inventory=${_test_inventory_adoc}"
          --attribute "aim-generated-tables=${_prov_tables}"
          --attribute "aim-source-provenance=${_source_note}"
          --attribute "aim-neo-comparison=${_neo_table}"
          --attribute "aim-series-table=${_series_table}"
          --attribute "aim-qc-appendices=${_qc_appendices}"
          --attribute "aim-cli-parameters=${_cli_params}"
          ${_test_graph_attribute_option} ${_water_contour_attribute_option} ${_water_view_attribute} ${_h4_event_graph_attribute_option}
          ${_quickstart_attribute}
          --out-file "${_docbook}.unchecked" "${_manual}/index.adoc"
  COMMAND "$<TARGET_FILE:aim_check_equations>" "${_docbook}.unchecked"
          ${_manual_sources}
  COMMAND "${CMAKE_COMMAND}" -E rename "${_docbook}.unchecked" "${_docbook}"
  DEPENDS ${_manual_sources} "${_source_note}" "${_example}" "${_example_jet}"
          "${_api}" "${_version_record}" "${_prov_json}" "${AIM_ASCIIDOCTOR}"
          ${_test_graph_dependencies} aim_check_equations
  COMMENT "Converting the AsciiDoc manual to DocBook"
  VERBATIM)

set(_latex "${_out}/aim-manual.tex")
set(_pdf "${_out}/aim-manual.pdf")
set(_html "${_out}/index.html")
if(NOT DEFINED AIM_MANUAL_PDF_INBOX)
  set(_pdf_inbox_default "$ENV{AIM_MANUAL_PDF_INBOX}")
  if(_pdf_inbox_default STREQUAL "")
    execute_process(
      COMMAND git -C "${CMAKE_SOURCE_DIR}" config --local --get aim.manualPdfInbox
      OUTPUT_VARIABLE _pdf_inbox_default OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  endif()
  set(AIM_MANUAL_PDF_INBOX "${_pdf_inbox_default}" CACHE PATH
      "Optional directory for a dated copy of each rebuilt AIM manual PDF")
endif()
set(_css "${_manual}/manual.css")
set(_svg_filter "${_manual}/svg-figures.lua")
set(_appendices_filter "${_manual}/appendices.lua")
set(_math_help_filter "${_manual}/math-help.lua")
set(_math_help_header "${_manual}/math-help.tex")
set(_pandoc_flags --from=docbook --standalone --toc --number-sections
                  "--lua-filter=${_appendices_filter}")

add_custom_command(
  OUTPUT "${_latex}"
  COMMAND "${AIM_PANDOC}" ${_pandoc_flags} --to=latex --top-level-division=chapter --toc-depth=1
          --variable=documentclass=report --variable=geometry:margin=25mm --variable=fontsize=11pt
          "--lua-filter=${_latex_code}" "--lua-filter=${_math_help_filter}"
          "--include-in-header=${_font_setup}" "--include-in-header=${_math_help_header}" "--output=${_latex}" "${_docbook}"
  DEPENDS "${_docbook}" "${_font_setup}" "${_latex_code}" "${_math_help_filter}" "${_math_help_header}" "${_appendices_filter}" "${AIM_PANDOC}"
  COMMENT "Generating the LaTeX edition"
  VERBATIM)
add_custom_command(
  OUTPUT "${_pdf}"
  COMMAND "${AIM_MANUAL_LATEX}" ${_tex_flags} aim-manual.tex
  COMMAND "${AIM_MANUAL_LATEX}" ${_tex_flags} aim-manual.tex
  COMMAND "${CMAKE_COMMAND}" "-DPDF=${_pdf}" "-DINBOX=${AIM_MANUAL_PDF_INBOX}"
          -P "${CMAKE_CURRENT_LIST_DIR}/aim_manual_pdf_inbox.cmake"
  DEPENDS "${_latex}" ${_figure_pdfs} "${_engine_record}" "${AIM_MANUAL_LATEX}"
          "${CMAKE_CURRENT_LIST_DIR}/aim_manual_pdf_inbox.cmake"
  WORKING_DIRECTORY "${_out}"
  COMMENT "Building the PDF manual and resolving its cross-references"
  VERBATIM)

add_custom_command(
  OUTPUT "${_html}"
  COMMAND "${AIM_PANDOC}" ${_pandoc_flags} --to=html5 "${_mathml_flag}" --embed-resources
          "--resource-path=${_out}" "--css=${_css}" "--lua-filter=${_svg_filter}"
          "--output=${_html}.unchecked" "${_docbook}"
  COMMAND "$<TARGET_FILE:aim_check_equations>" --html "${_docbook}" "${_html}.unchecked"
  COMMAND "${CMAKE_COMMAND}" -E rename "${_html}.unchecked" "${_html}"
  DEPENDS "${_docbook}" ${_figure_svgs} "${_css}" "${_svg_filter}" "${_appendices_filter}" "${AIM_PANDOC}"
          aim_check_equations
  COMMENT "Building the standalone HTML edition with MathML and embedded vector figures"
  VERBATIM)

# The separately built live PDF keeps the regular vector poster as page
# artwork and uses a native PDF 3D annotation for the saved water state.
if(_aim_live_pdf_enabled)
    set(_live_tex "${_out}/aim-manual-live.tex")
    set(_live_raw_pdf "${_out}/aim-manual-live-raw.pdf")
    set(_live_pdf "${_out}/aim-manual-live.pdf")
    set(_live_filter "${_manual}/live-pdf.lua")
    set(_live_header "${_manual}/live-pdf.tex")
    add_custom_command(OUTPUT "${_live_tex}"
      COMMAND "${AIM_PANDOC}" ${_pandoc_flags} --to=latex --top-level-division=chapter --toc-depth=1
              --variable=documentclass=report --variable=geometry:margin=25mm --variable=fontsize=11pt
              "--lua-filter=${_latex_code}" "--lua-filter=${_math_help_filter}" "--lua-filter=${_live_filter}"
              "--include-in-header=${_font_setup}" "--include-in-header=${_math_help_header}"
              "--include-in-header=${_live_header}" "--output=${_live_tex}" "${_docbook}"
      DEPENDS "${_docbook}" "${_font_setup}" "${_latex_code}" "${_math_help_filter}"
              "${_math_help_header}" "${_live_filter}" "${_live_header}" "${_appendices_filter}" "${AIM_PANDOC}"
      COMMENT "Generating a LaTeX edition with a native 3D annotation"
      VERBATIM)
    add_custom_command(OUTPUT "${_live_raw_pdf}"
      COMMAND "${AIM_MANUAL_LATEX}" ${_tex_flags} -jobname=aim-manual-live-raw aim-manual-live.tex
      COMMAND "${AIM_MANUAL_LATEX}" ${_tex_flags} -jobname=aim-manual-live-raw aim-manual-live.tex
      DEPENDS "${_live_tex}" "${_live_model}" ${_figure_pdfs} "${_engine_record}" "${AIM_MANUAL_LATEX}"
      WORKING_DIRECTORY "${_out}"
      COMMENT "Typesetting the live 3D PDF with the static vector poster"
      VERBATIM)
    if(AIM_QPDF)
      add_custom_command(OUTPUT "${_live_pdf}"
        COMMAND "${AIM_QPDF}" --warning-exit-0 "${_live_raw_pdf}" "${_live_pdf}"
        COMMAND "${AIM_QPDF}" --check "${_live_pdf}"
        DEPENDS "${_live_raw_pdf}" "${AIM_QPDF}" VERBATIM)
    else()
      add_custom_command(OUTPUT "${_live_pdf}"
        COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_live_raw_pdf}" "${_live_pdf}"
        DEPENDS "${_live_raw_pdf}" VERBATIM)
    endif()
    add_custom_target(aim_manual_live_pdf DEPENDS "${_live_pdf}")
endif()

set(_context_src "${_out}/aim-manual-context.tex")
set(_context_setup "${_manual}/context-setup.tex")
set(_context_plate "${_manual}/context-projection.tex")
set(_context_math "${_manual}/context-math.lua")
set(_context_tables "${_manual}/context-tables.lua")
add_custom_command(
  OUTPUT "${_context_src}"
  COMMAND "${AIM_PANDOC}" ${_pandoc_flags} --to=context --top-level-division=chapter
          "--lua-filter=${_context_math}" "--lua-filter=${_context_tables}" "--lua-filter=${_math_help_filter}"
          "--include-in-header=${_context_setup}" "--include-after-body=${_context_plate}"
          "--output=${_context_src}" "${_docbook}"
  DEPENDS "${_docbook}" "${_context_setup}" "${_context_plate}" "${_context_math}" "${_context_tables}" "${_math_help_filter}"
          "${_appendices_filter}" "${AIM_PANDOC}"
  COMMENT "Generating the ConTeXt edition and its native MetaPost plate"
  VERBATIM)
add_custom_target(aim_manual_context_source DEPENDS "${_context_src}" ${_figure_pdfs})
if(AIM_CONTEXT)
  set(_context_pdf "${_out}/aim-manual-context.pdf")
  add_custom_command(
    OUTPUT "${_context_pdf}"
    COMMAND "${AIM_CONTEXT}" --batchmode --nonstopmode aim-manual-context.tex
    DEPENDS "${_context_src}" ${_figure_pdfs} "${AIM_CONTEXT}"
    WORKING_DIRECTORY "${_out}"
    COMMENT "Building the ConTeXt and MetaPost PDF"
    VERBATIM)
  add_custom_target(aim_manual_context DEPENDS "${_context_pdf}")
endif()

foreach(_guide IN LISTS _guide_sources)
  string(REGEX REPLACE "[.]adoc$" "" _guide_base "${_guide}")
  add_custom_command(
    OUTPUT "${_guide_base}.html" "${_guide_base}.pdf"
    COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/tools/build_manual_guides.sh"
            "${_guide}" "${_css}" "${_font_setup}" "${AIM_MANUAL_LATEX}" "${AIM_ASCIIDOCTOR}" "${AIM_PANDOC}"
            "${_mathml_flag}"
    DEPENDS "${_guide}" "${_css}" "${_font_setup}" "${_latex_code}" "${_engine_record}" "${AIM_MANUAL_LATEX}"
            "${AIM_ASCIIDOCTOR}" "${AIM_PANDOC}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/build_manual_guides.sh"
    VERBATIM)
  list(APPEND _guide_html "${_guide_base}.html")
  list(APPEND _guide_pdfs "${_guide_base}.pdf")
endforeach()
add_custom_target(aim_manual_guides DEPENDS ${_guide_html} ${_guide_pdfs})

add_custom_target(aim_manual_html DEPENDS "${_html}")
add_custom_target(aim_manual_latex DEPENDS "${_latex}" ${_figure_pdfs})
add_custom_target(aim_manual_pdf DEPENDS "${_pdf}")
add_custom_target(aim_manual DEPENDS aim_manual_html aim_manual_pdf aim_manual_context_source)
if(TARGET aim_manual_context)
  add_dependencies(aim_manual aim_manual_context)
endif()

add_custom_target(aim_manual_html_figures DEPENDS ${_figure_svgs})
add_dependencies(aim_manual_html aim_manual_html_figures)
if(TARGET aim_manual_water_scene)
  add_dependencies(aim_manual_html aim_manual_water_scene)
endif()
if(TARGET aim_manual_context)
  add_dependencies(aim_manual_context aim_manual_context_source)
endif()
# The Makefile generator repeats shared custom-output rules in each consumer's
# build.make. Fan out only after common DocBook/API/figure outputs are complete,
# or a clean parallel aggregate build can run the same generator more than once.
# Ninja uses a single global DAG and schedules independent streams concurrently.
if(NOT CMAKE_GENERATOR MATCHES "^Ninja")
  add_custom_target(aim_manual_shared_inputs DEPENDS "${_docbook}" ${_figure_pdfs})
  add_dependencies(aim_manual_html_figures aim_manual_shared_inputs)
  if(TARGET aim_manual_water_scene)
    add_dependencies(aim_manual_water_scene aim_manual_shared_inputs)
  endif()
  if(TARGET aim_manual_live_pdf)
    add_dependencies(aim_manual_live_pdf aim_manual_shared_inputs)
    if(TARGET aim_manual_water_scene)
      add_dependencies(aim_manual_live_pdf aim_manual_water_scene)
    endif()
  endif()
  add_dependencies(aim_manual_pdf aim_manual_shared_inputs)
  add_dependencies(aim_manual_context_source aim_manual_shared_inputs)
endif()

add_executable(aim_manual_example EXCLUDE_FROM_ALL "${_example}")
target_link_libraries(aim_manual_example PRIVATE aim)
target_compile_definitions(aim_manual_example PRIVATE
  AIM_MANUAL_EXAMPLE_THREAD_COUNT=${AIM_TEST_THREAD_COUNT})
aim_apply_c_flags(aim_manual_example FALSE)
add_executable(aim_manual_example_jet EXCLUDE_FROM_ALL "${_example_jet}")
target_link_libraries(aim_manual_example_jet PRIVATE aim)
aim_apply_c_flags(aim_manual_example_jet FALSE)
add_custom_target(aim_manual_check
  COMMAND "${CMAKE_COMMAND}" -E env
          "OMP_NUM_THREADS=1" "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1"
          "BLIS_NUM_THREADS=1" "VECLIB_MAXIMUM_THREADS=1"
          "$<TARGET_FILE:aim_manual_example>"
  COMMAND "${CMAKE_COMMAND}" -E env
          "OMP_NUM_THREADS=1" "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1"
          "BLIS_NUM_THREADS=1" "VECLIB_MAXIMUM_THREADS=1"
          "$<TARGET_FILE:aim_manual_example_jet>"
  DEPENDS aim_manual aim_manual_example aim_manual_example_jet
  COMMENT "Checking the C callers documented in the manual"
  VERBATIM)

add_custom_target(aim_manual_quick_locks DEPENDS aim_manual_gen aim_manual_source_lock "${_neo_table}")
add_executable(test_manual_provenance_c "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_manual_provenance.c")
target_link_libraries(test_manual_provenance_c PRIVATE aim)
target_include_directories(test_manual_provenance_c PRIVATE "${_manual}")
aim_apply_c_flags(test_manual_provenance_c FALSE)
add_dependencies(test_manual_provenance_c aim_manual_quick_locks)
file(GENERATE OUTPUT "${_out}/sha256-abc.txt" CONTENT "abc")
add_test(NAME c_manual_provenance COMMAND test_manual_provenance_c "${CMAKE_CURRENT_SOURCE_DIR}" "${_prov_json}" "${_out}/sha256-abc.txt")

set(_replay "${_out}/replay")
file(MAKE_DIRECTORY "${_replay}/generated" "${_replay}/programs")
add_test(NAME manual_native_comparison_verify COMMAND "${CMAKE_COMMAND}"
         ${_neo_args} -DVERIFY=ON -P "${_neo_script}")
add_custom_target(aim_manual_series_data DEPENDS "${_neo_table}" "${_series_table}" "${_series_data}")
add_dependencies(aim_manual aim_manual_provenance_gen aim_manual_series_data)
add_test(NAME manual_provenance_prepare
         COMMAND "${CMAKE_COMMAND}" --build "${CMAKE_BINARY_DIR}" --config "$<CONFIG>"
                 --target aim_manual_provenance_gen aim_manual_series_data)
set_tests_properties(manual_provenance_prepare PROPERTIES
                     FIXTURES_SETUP aim_manual_provenance_ready
                     RESOURCE_LOCK manual_replay)
add_test(NAME manual_series_verify COMMAND aim_manual_gen --verify-series "${_replay}/generated" "${_prov_dir}")
add_test(NAME manual_provenance_verify COMMAND aim_manual_gen --verify
         "${CMAKE_CURRENT_SOURCE_DIR}" "${_replay}" "${_out}")
set_tests_properties(c_manual_provenance manual_series_verify manual_provenance_verify
                     PROPERTIES ENVIRONMENT "${_manual_math_env}"
                                FIXTURES_REQUIRED aim_manual_provenance_ready)

add_custom_target(aim_manual_native_check
  COMMAND "${CMAKE_COMMAND}" ${_neo_args} -DVERIFY=ON -P "${_neo_script}"
  DEPENDS "${_neo_table}" VERBATIM)
add_dependencies(aim_manual aim_manual_native_check)

# Assemble a publishable mirror in the build tree. The target never writes to Caddy.
set(_mirror "${_out}/mirror")
add_custom_target(aim_manual_assets
  COMMAND "${CMAKE_COMMAND}" -E rm -rf "${_mirror}"
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_mirror}/manual/programs" "${_mirror}/assets"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_pdf}" "${_html}" ${_context_pdf} "${_mirror}/manual/"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different ${_guide_pdfs} ${_guide_html} "${_mirror}/manual/programs/"
  COMMAND "${CMAKE_COMMAND}" -E copy_directory "${_test_zoo_root}" "${_mirror}/zoo/aim/tests"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different ${_scenes} "${_prov_json}" "${_series_data}" "${_source_manifest}" "${_mirror}/assets/"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_site_basin_svg}" "${_mirror}/assets/h2o-basin-plane.svg"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different ${_site_static_assets} "${_mirror}/assets/"
  DEPENDS aim_manual aim_manual_guides aim_manual_native_check aim_manual_test_zoo
          "${_site_basin_svg}" ${_site_static_assets} VERBATIM)
if(TARGET aim_manual_water_scene)
  add_dependencies(aim_manual_assets aim_manual_water_scene)
  add_custom_command(TARGET aim_manual_assets POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${_mirror}/manual/figures"
    COMMAND "${CMAKE_COMMAND}" -E copy_directory "${_water_view_dir}" "${_mirror}/manual/figures/h2o-scene"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_water_contour_svg}" "${_mirror}/manual/figures/" VERBATIM)
endif()
if(TARGET aim_manual_live_pdf)
  add_dependencies(aim_manual_assets aim_manual_live_pdf)
  add_custom_command(TARGET aim_manual_assets POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_live_pdf}" "${_mirror}/manual/" VERBATIM)
endif()
if(AIM_MANUAL_NEO_RESULTS)
  add_custom_command(TARGET aim_manual_assets POST_BUILD
    COMMAND "${CMAKE_COMMAND}" ${_neo_args} -DVERIFY=ON "-DARCHIVE=${_mirror}/zoo/neo_compare"
            -P "${_neo_script}" VERBATIM)
endif()
if(TARGET aim_wasm)
  add_dependencies(aim_manual_assets aim_wasm)
  add_custom_command(TARGET aim_manual_assets POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${_mirror}/wasm"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${AIM_WASM_MODULE}" "${_mirror}/wasm/aim.wasm" VERBATIM)
endif()
# The data of the playground molecule menu (AIM_MOLECULE_DATA_DIR, cmake/aim_wasm.cmake), listed in the manifest.
if(EXISTS "${AIM_MOLECULE_DATA_DIR}/index.json")
  add_custom_command(TARGET aim_manual_assets POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E copy_directory "${AIM_MOLECULE_DATA_DIR}" "${_mirror}/assets/molecules" VERBATIM)
endif()
add_custom_command(TARGET aim_manual_assets POST_BUILD
  COMMAND "${CMAKE_COMMAND}" "-DROOT=${_mirror}" "-DGEN=$<TARGET_FILE:aim_manual_gen>"
          -P "${CMAKE_CURRENT_LIST_DIR}/aim_manual_artifacts.cmake" VERBATIM)

set(AIM_SITE_OUTPUT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/docs" CACHE PATH "Destination for the generated site")
add_executable(aim_text_site_gen EXCLUDE_FROM_ALL "${_manual}/aim_text_site.c")
set(_gemini_aim "${AIM_SITE_OUTPUT_DIR}/text/gemini/aim")
set(_gopher_aim "${AIM_SITE_OUTPUT_DIR}/text/gopher/aim")
add_custom_target(aim_text_site
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${_gemini_aim}" "${_gopher_aim}"
  COMMAND "$<TARGET_FILE:aim_text_site_gen>" "${_gemini_aim}/index.gmi" "${_gemini_aim}/guide.gmi"
          "${_gopher_aim}/gophermap" "${_gopher_aim}/guide.txt"
  DEPENDS aim_text_site_gen
  COMMENT "Generating the AIM Gemini capsule and Gopher text site"
  VERBATIM)
add_custom_target(aim_site
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${AIM_SITE_OUTPUT_DIR}/manual"
          "${AIM_SITE_OUTPUT_DIR}/programs" "${AIM_SITE_OUTPUT_DIR}/assets"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_html}" "${AIM_SITE_OUTPUT_DIR}/manual/index.html"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_prov_json}" "${_series_data}" "${_source_manifest}" "${_mirror}/SHA256SUMS"
          "${_prov_dir}/h2-scene.svg" "${_prov_dir}/h2o-scene.svg" "${_prov_dir}/scenes.js"
          "${AIM_SITE_OUTPUT_DIR}/assets/"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_site_basin_svg}" "${AIM_SITE_OUTPUT_DIR}/assets/h2o-basin-plane.svg"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different ${_site_static_assets} "${AIM_SITE_OUTPUT_DIR}/assets/"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different ${_guide_html} "${AIM_SITE_OUTPUT_DIR}/programs/"
  DEPENDS aim_manual_assets aim_manual_provenance_gen aim_text_site "${_site_basin_svg}" ${_site_static_assets}
  COMMENT "Staging the HTML manual, program guides, provenance and scenes"
  VERBATIM)
if(TARGET aim_manual_water_scene)
  add_custom_command(TARGET aim_site POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${AIM_SITE_OUTPUT_DIR}/manual/figures"
    COMMAND "${CMAKE_COMMAND}" -E copy_directory "${_water_view_dir}" "${AIM_SITE_OUTPUT_DIR}/manual/figures/h2o-scene"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_water_contour_svg}" "${AIM_SITE_OUTPUT_DIR}/manual/figures/" VERBATIM)
endif()
if(TARGET aim_manual_live_pdf)
  add_custom_command(TARGET aim_site POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${_live_pdf}" "${AIM_SITE_OUTPUT_DIR}/manual/" VERBATIM)
endif()
if(NOT AIM_SITE_OUTPUT_DIR STREQUAL "${CMAKE_CURRENT_SOURCE_DIR}/docs")
  add_custom_command(TARGET aim_site POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${CMAKE_CURRENT_SOURCE_DIR}/docs/index.html"
            "${CMAKE_CURRENT_SOURCE_DIR}/docs/playground.html" "${AIM_SITE_OUTPUT_DIR}/" VERBATIM)
endif()
if(EXISTS "${AIM_MOLECULE_DATA_DIR}/index.json")
  file(REAL_PATH "${AIM_MOLECULE_DATA_DIR}" _molecule_data)
  if(NOT _molecule_data STREQUAL "${AIM_SITE_OUTPUT_DIR}/assets/molecules")
    add_custom_command(TARGET aim_site POST_BUILD
      COMMAND "${CMAKE_COMMAND}" -E copy_directory "${_molecule_data}" "${AIM_SITE_OUTPUT_DIR}/assets/molecules" VERBATIM)
  endif()
endif()
if(TARGET aim_wasm)
  add_dependencies(aim_site aim_wasm)
  add_custom_command(TARGET aim_site POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${AIM_SITE_OUTPUT_DIR}/wasm"
    COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${AIM_WASM_MODULE}" "${AIM_SITE_OUTPUT_DIR}/wasm/aim.wasm"
    VERBATIM)
endif()
