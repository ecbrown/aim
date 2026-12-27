# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

function(aim_manual_source_paths output root)
  file(GLOB_RECURSE paths LIST_DIRECTORIES FALSE RELATIVE "${root}" ${ARGN}
       "${root}/src/*.c" "${root}/src/*.h" "${root}/include/*.h"
       "${root}/manual/*.c" "${root}/manual/*.h" "${root}/manual/*.adoc"
       "${root}/manual/*.lua" "${root}/manual/*.tex" "${root}/manual/*.svg" "${root}/manual/*.css" "${root}/manual/*.html"
       "${root}/schemas/*.json" "${root}/cmake/*.cmake"
       "${root}/tests/*.c" "${root}/tests/*.h" "${root}/tests/cmake/*.cmake"
       "${root}/tests/data/*" "${root}/examples/*.c" "${root}/examples/*.h"
       "${root}/docs/assets/molecules/*")
  list(APPEND paths CMakeLists.txt CITATION.cff CONVENTIONS.md HOST_SYNC_SPEC.md LICENSE LICENSE-CONTENT.md QC_INTEGRATION_ROADMAP.md
       docs/index.html docs/assets/gallery-visual-provenance.json docs/assets/h2o-basin-plane.svg
       docs/assets/o2-symmetry-plane.svg docs/assets/tetrahedrane-saddle.svg
       docs/playground.html docs/gallery.html docs/zoo-viewer.html docs/downloads.html docs/zoo-viewer.html
       tools/build_manual_guides.sh tools/bundle_hosted_aim.cmake tools/vendor_hosted_aim.sh tests/test_vendor_hosted_aim.sh
       tools/publish_aim_asset_snapshot.sh
       tools/run_ctest.sh tools/run_qc_cmake_queue.sh tools/build_and_test_qc_host.sh tools/qc_pybertha_probe.c
       tools/qc_report.sh tools/qc_contributor.sh docs/qc-contributing.md
       tools/aim_molecule_menu.c tools/build_molecule_menu.sh tools/molecule_menu.tsv)
  list(SORT paths)
  set(${output} "${paths}" PARENT_SCOPE)
endfunction()
