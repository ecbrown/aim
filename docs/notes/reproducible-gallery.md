<!-- Copyright (C) 2026 Eric C. Brown; SPDX-License-Identifier: MIT -->

# Reproducible scientific gallery

This guide points to existing computed states and gives the short source-tree commands for the bundled gallery and molecular-ion controls. Each link has a stated scope. Viewing or replaying a saved state does not rerun the quantum-chemistry host calculation.

## Open the verified scenes

| Example | Open | Reproduction source and recorded scope |
|---|---|---|
| Upright water, both symmetry-plane sections | [AIM playground](https://ericcbrown.com/aim/playground.html) | Load the [verified water WFX](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/exports/lsdalton-inprocess-bie3d.wfx) (SHA-256 `9e95fe2e00ae1daf1138ac3457e2fe328fcb7ab319197f7e70f29ee934eca412`). The saved browser receipt records two 97×97 owner grids, 9409 assigned samples in each, and two IAS meshes. Keep mirror planes, basin fills, and IAS enabled. The [case page](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/) and [package SHA256SUMS](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/SHA256SUMS) bind the WFX to the RHF/6-31G* water state; the manifest SHA-256 is `6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9`. |
| Water molecular-plane basin section | [published Figure B.2 SVG](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/visuals/molecular-plane-b2.svg) · [checked-in water section](../assets/h2o-basin-plane.svg) · [interactive 3D scene](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/visuals/viewer.html) | The scene records both certified C2v planes, a sampled molecular-plane owner section, the two IAS meshes, 150 gradient trajectories, and 11 contour polylines. The static SVG shows the single molecular-plane section; the 3D viewer has controls for all recorded symmetry planes, basin sections, and IAS surfaces. It uses saved state bytes and did not rerun SCF or BIE integration. Published scene SHA-256 `6a400a3cf0d7e04cbd15b8657b6ef7b7af7b8e334be3cd8f11ece68d8ce4c394`; published B.2 SVG SHA-256 `c45f8a580e1f30f555869e040a70a889eff57ccdcb12f9ecf239941b7f96ef3f`; published viewer SHA-256 `c99e79071dae71326be9454130ad71283012e03edf507c6ca608a73de3df34b4`; checked-in water section SVG SHA-256 `4a3668c00df5f6b77cac9d72daffdaa6e78968cd3e5fcc36e120ab4ecb277d4e`. |
| Tetrahedrane | [interactive gallery](https://ericcbrown.com/aim/gallery/#tetrahedrane) · [static saddle section](../assets/tetrahedrane-saddle.svg) | Input WFX: [`tests/data/tetrahedrane_rhf_def2tzvp.wfx`](../../tests/data/tetrahedrane_rhf_def2tzvp.wfx), SHA-256 `dd16d7ce2f9b954d5fb2166ef27fcd592833fb237086d72b4e4372e610fb8acb`. Static SVG SHA-256 `ecde3d95e8af491ef4b65911dea191acb44bda4781f36527f65fcafe5e9209a5`; its source gallery JSON SHA-256 is `d09a80ba755b24fe57eb1d4e310ca98fe03d7a5cb7a06f0f582cf7cdee847ce0`. The static section is through recorded bond critical point 9, using a 41×41 density grid with half-span 0.380 bohr and density-relative contour levels. |
| Relativistic molecular example | [DIRAC H₂ 4C-DC DHF viewer](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/dirac/h2-4c-dc-dhf-r14/f758bf6cdc53b656ecd3b74409891be24d7eb027ff932041d90aa59742c1b46c/visuals/viewer.html) · [case record](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/dirac/h2-4c-dc-dhf-r14/f758bf6cdc53b656ecd3b74409891be24d7eb027ff932041d90aa59742c1b46c/index.html) · [package SHA256SUMS](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/dirac/h2-4c-dc-dhf-r14/f758bf6cdc53b656ecd3b74409891be24d7eb027ff932041d90aa59742c1b46c/SHA256SUMS) | One selected closed-shell 4C-DC DHF state at R=1.4 bohr, D₂h:Ag. DIRAC source is `f50f93e53657cbc524f281f226376ccce32fc352`; the test input is `inputs/h2_4c_dhf.inp` (SHA-256 `d966cf7c569b926e481665c2f133570c8b9f26a38d8d93614f57de3e9b4b78b2`) with geometry `inputs/h2_4c_dhf.mol` (`764abbd83b039548ef1ebb65e1188865cace8a8835acee4b1427ff526d6bc071`). Native AIM-H5 SHA-256 `04361f0c88af6cbf9a97a217711359a7143ab2a8b5cf0d05f5ca5bb84b9df68f`; WFX `0f2f2973cd855080d6b8f24c70d0d1194073a8a3c521312967fe8e00ba768db4`; scene JSON `d2c9b243035b510db53e4701427ed6c93598acbf5ea07fc8b54e610635f8d21b`; viewer `6cd7dd0471af74d10bd8a373abc10d12fd02282340bd5bdfa45e28d21d82a470`. Its package manifest SHA-256 is `f758bf6cdc53b656ecd3b74409891be24d7eb027ff932041d90aa59742c1b46c`. This is one verified state; its recorded regional field energy is not a canonical BIE or an energy-closure claim. |

The saved water scene's generation command and viewer provenance are in its [visual provenance JSON](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/visuals/visual-provenance.json). The 4C-DHF [native receipt](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/dirac/h2-4c-dc-dhf-r14/f758bf6cdc53b656ecd3b74409891be24d7eb027ff932041d90aa59742c1b46c/receipt.json) and [source provenance](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/dirac/h2-4c-dc-dhf-r14/f758bf6cdc53b656ecd3b74409891be24d7eb027ff932041d90aa59742c1b46c/source-provenance.json) bind the external host run, binary, source, input, H5, WFX and viewer.

The checked-in water and tetrahedrane asset hashes and input provenance are recorded in [`gallery-visual-provenance.json`](../assets/gallery-visual-provenance.json) (SHA-256 `fd083889d78271e16e8b968fc977b997aa8064789de8b7d98def17791fef19b6`). The water B.2 SVG is one planar cut. For the two-plane live view, use the WFX upload above; the 2026-12-21 browser receipt records WASM SHA-256 `9734fe8b2eee15616e1928fef5ffa4a19d26c23b94492d28260c36e12d2d58e1` and receipt SHA-256 `3a88a03e870b310a65024b3ef50eecf58173c98a2de586bb366147a003c9bf29`.

## Regenerate the source gallery

From the repository root, configure and build only the gallery target:

```sh
cmake -S . -B build-gallery -G Ninja \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo -DAIM_ENABLE_HDF5=ON \
  -DAIM_TEST_THREAD_COUNT=8 -DAIM_TEST_BLAS_THREAD_COUNT=1
cmake --build build-gallery --target aim_gallery_assets aim_cli --parallel 8
```

Open `build-gallery/gallery/index.html`. The target builds `aim_gallery_gen`, then generates `gallery.json`, `water.svg`, and `tetrahedrane.svg` from the checked-in tetrahedrane WFX and the water series implemented in [`manual/aim_gallery.c`](../../manual/aim_gallery.c). The interactive page exposes the computed water insertion frames and the recorded H–H saddle contour section at its topology transition, plus the tetrahedrane graph and saddle sections.

For a separate upright water molecular-plane SVG from the checked-in RHF/6-31G* test WFX, build the generator and run its basin-and-contour mode:

```sh
cmake --build build-gallery --target aim_gallery_gen --parallel 8
build-gallery/aim_gallery_gen --water-contour-basins \
  tests/data/h2o_rhf_631gs.wfx build-gallery/gallery/water-b2-replay.svg
```

Input SHA-256: `0cc61468e9236f373375feb26a716d08fb638eb20884aab1523c057ed77f0a58`. The command computes a molecular-plane density/contour and basin-section view from this scalar WFX. It is a local replay of the Figure B.2 class, not the two-plane browser demonstration above. The original tracked B.2 SVG provenance names `aim_gallery_gen --water-basins`; its output and exact historical source are preserved by the provenance file.

The water Zoo scene was generated from the saved AIM-H5 state (`analysis/prior-standalone-bie-v004.aimh5`, SHA-256 `a49cbf0ba16196ad286962cbb4763757fcb876b8cd001c7cb3290e0becb90796`). From the package root, the equivalent scene commands are:

```sh
aim scene --input analysis/prior-standalone-bie-v004.aimh5 \
  --output visuals/scene.json --format json --scene-layers 127 \
  --scene-path-max-step 0.005 --scene-path-max-steps 4096 --threads 8
aim scene --input analysis/prior-standalone-bie-v004.aimh5 \
  --output visuals/molecular-graph.svg --format svg --scene-layers 127 \
  --scene-path-max-step 0.005 --scene-path-max-steps 4096 --threads 8
```

The archived provenance records the original input name as `analysis/standalone-bie-v004.aimh5`, while the package manifest names the same hashed bytes with a `prior-` prefix. The commands above use the current manifest path. Exact original renderer provenance is AIM 0.0.4 commit `7d1d9b21998cc9753c7fa2e452f5b940e2753354`, executable SHA-256 `16dacae32672a335d13222da50495ffd92c2929675d46bf5dba96b5a3c9b6c97`; see the case's `visuals/visual-provenance.json` for the viewer pin.

## H₂⁺ and HD⁺ joint and spacetime controls

These built-in four-rung calculations use the analytic molecular-ion models and fixed parameters in AIM source; they do not read a molecular WFX. Run one species at a time:

```sh
AIM_CPUS=8 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  build-gallery/bin/aim fci h2+ --series
AIM_CPUS=8 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  build-gallery/bin/aim fci hd+ --series
```

Each report distinguishes the joint quantum-nuclear manifold, classical comparator line, spatial critical points, and spacetime Hessian. The source regression [`tests/test_fci_stark.c`](../../tests/test_fci_stark.c) (SHA-256 `016d8d757d820bca36bd9b9251b55abd3867a13faa8556375c5272faaec25a24`) asserts the stationary worldline ridge has rank 3 and the coherent event has rank 4, signature −2. The full modular/hosted test pair is:

```sh
cmake --build build-gallery --target test_fci_stark_c test_fci_stark_hosted_c --parallel 8
AIM_TEST_THREAD_COUNT=8 AIM_TEST_BLAS_THREAD_COUNT=1 AIM_CTEST_JOBS=1 \
  tools/run_ctest.sh build-gallery --output-on-failure \
  -R '^(c_fci_stark|c_fci_stark_hosted)$'
```

The CTest entry is labeled slow because it also checks the neighboring ETO, FCI, shielding, and precision paths. The two CLI commands are the focused four-rung reports; the CTest pair is the broader regression.

## H₄³⁺ research anchor

The historical [H₄³⁺ Coulomb-explosion scene](https://ericcbrown.com/QTAIM/h4-explode/) is a research anchor, not a claim that the experimental dynamics have been regenerated in this release. The C17 regression [`tests/test_h4_coulomb_explosion.c`](../../tests/test_h4_coulomb_explosion.c), SHA-256 `54a35c9c2e461d6f2202b1bf183a6cec614017e02ae474900aee8ef3a67374ae`, pins the historical scene JSON hash `9b8848065277174b5f567b1e8d6dccc6170b35fe95c2e4c5d8867dd41f7f927a` and checks embedded event/topology references, clamped one-electron invariance controls, and a separate finite-space H₄²⁺ correlated control. It does not load that JSON file. At this audit (2026-12-21), the live page's JSON bytes hashed to `92f85b4f009ac84e227b66c7faa625bf38e3440e87e438de6db02fdc4474fa20`, so the live file is not the exact test source anchor. The test does not reproduce the historical Born–Huang wavepacket, swept-cusp field, or all five spacetime signatures. Its connectors are schematic where the historical scene has no gradient paths.

[<img src="https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion.gif" width="640" alt="Animation of the H₄³⁺ research model flying apart, with its critical points marked">](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion.mp4)

Films of the historical scene: [the explosion](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion.mp4) and [a slice with time as a direction](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-spacetime.mp4). Both scenes are also available [for Blender](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion-for-blender.zip).

Run the experimental pair only when you intend to run that anchor:

```sh
cmake --build build-gallery --target \
  test_h4_coulomb_explosion_c test_h4_coulomb_explosion_hosted_c --parallel 8
AIM_RUN_EXPERIMENTAL=1 AIM_TEST_THREAD_COUNT=8 \
  AIM_TEST_BLAS_THREAD_COUNT=1 AIM_CTEST_JOBS=1 \
  tools/run_ctest.sh build-gallery --output-on-failure \
  -R '^c_h4_coulomb_explosion(_hosted)?$'
```

## Scope and limits

- Gallery SVG/JSON and Zoo scene files are state-specific. Their manifests identify input bytes, source/build pins, and serialized output; do not infer host-wide program qualification from an example.
- The water playground receipt validates its recorded WFX route and owner grids. It does not claim a basin fill is a closed three-dimensional volume; the 97×97 colors are finite plane cuts.
- The DIRAC H₂ viewer is a verified selected-state graph. Its page and manifest preserve the H5/WFX data and reader audit; use the pinned DIRAC test and input if rerunning the host SCF rather than treating scene replay as a host rerun.
- H₄³⁺ is an experimental anchor. Its existing source control and the historical wavepacket scene have distinct roles.
- The live two-plane browser receipt is a local verification artifact, not a file in this checkout. Its WASM and receipt SHA-256 values above let the scene-state claim be checked against the preserved receipt.
- The published water B.2 styling is display-only and records the helper hash/command descriptor in the Zoo case. The saved scene and raw graph are bound to the state; the exact style helper source is not part of this repository.
- The molecular-ion series takes its configuration from C17 source, not a WFX. H₄³⁺'s test also does not download or regenerate the historical wavepacket source; it checks the embedded, source-bound references.
- The historical H₄³⁺ scene's exact test-pinned JSON is outside this repository; the live page serves different JSON bytes. Use the embedded C17 reference for the test, not a browser download as a substitute.
- No new host SCF, basin integration, BIE calculation, gallery build, or test was run while writing this guide.
