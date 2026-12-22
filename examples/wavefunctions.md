<!-- Copyright (C) 2026 Eric C. Brown -->
# AIM example wavefunctions

These inputs are installed with AIM under `share/aim/examples` within the installation prefix. They are the original computed WFX files used in the source repository's numerical tests and molecular gallery. The names below identify the supplied finite-basis states.

| Installed file | System and method | SHA-256 |
| --- | --- | --- |
| `h2o.wfx` | Neutral singlet water, RHF/6-31G* (10 electrons) | `0cc61468e9236f373375feb26a716d08fb638eb20884aab1523c057ed77f0a58` |
| `h2o_4c_dcb.wfx` | Neutral singlet water, finite-Gaussian 4C-DCB DHF/STO-3G (10 electrons, ChronusQ) | `284cf7c007ed2d1139cd2e0e6cfbca90a04d51a483435277b3d7f61767906b8f` |
| `c4h4.wfx` | Neutral singlet tetrahedrane, RHF/def2-TZVP (28 electrons) | `dd16d7ce2f9b954d5fb2166ef27fcd592833fb237086d72b4e4372e610fb8acb` |

The source paths are `tests/data/h2o_rhf_631gs.wfx`, `tests/data/h2o_4c_dcb_sto3g.wfx`, and `tests/data/tetrahedrane_rhf_def2tzvp.wfx`. The original WFX bytes are preserved. The data and accompanying documentation are distributed with the project's [content license](https://github.com/ecbrown/aim/blob/v1.0.0/LICENSE-CONTENT.md), also provided in this directory.

## Run the examples

Set `aim_prefix` to the prefix where AIM is installed (for a distribution package it is commonly `/usr`; a user installation may be `$HOME/.local`). If pkg-config can locate the installed package, `pkg-config --variable=examplesdir aim` reports the example directory directly.

```sh
aim_prefix=/usr
aim_examples="$aim_prefix/share/aim/examples"
aim inspect "$aim_examples/h2o.wfx"
aim run "$aim_examples/h2o.wfx" --h5 h2o.aimh5 --json h2o.json \
  --bie off --symmetry auto
aim verify --audit h2o.aimh5
aim scene h2o.aimh5 --format json --out h2o-scene.json

aim inspect "$aim_examples/h2o_4c_dcb.wfx"
aim run "$aim_examples/h2o_4c_dcb.wfx" --h5 h2o_4c_dcb.aimh5 --json h2o_4c_dcb.json \
  --bie off --symmetry auto
aim verify --audit h2o_4c_dcb.aimh5

aim inspect "$aim_examples/c4h4.wfx"
aim scene "$aim_examples/c4h4.wfx" --df exact --format svg --out c4h4.svg
```

For relativistic water (`h2o_4c_dcb.wfx`, spatial `J0_space` slice of the finite-Gaussian 4C-DCB DHF state, stationary `rank4 = 3` worldline ridge, single-determinant expectation value on the fixed Born–Oppenheimer nuclei), `--bie off` completes topology and basin population integration in about 25 seconds on 4 threads (`C2v`). Requesting `--bie auto` invokes the full `punctured_maxwell_field` 4C-DCB regional field integration (order one hour on 8 CPU cores); for a faster whole-molecule native-operator check on the same input, pass `--bie on --bie-partition topological_component_sum` (about 45 seconds on 8 performance cores).

The water run constructs topology and basin populations. For a state with matching pair and Hamiltonian data, run the corresponding `aim run` command with `--bie auto` and a new output name to request the supported basin interaction energy route. The tetrahedrane scene computes exact density topology with automatic symmetry and gives 23 critical points (8 nuclear, 10 bond, 4 ring and 1 cage). The full tetrahedrane basin integration requires a separate numerical closure check. The analysis files are written in your current working directory.

In the 1.0.0 package preparation, the tetrahedrane full topological basin run reported `AIM_ERR_CONVERGE`. Its raw population sum was 26.680020 electrons against the wavefunction's 28 electrons, and all eight basins were marked unconverged. Additional radial-depth and finer-scale attempts retained that refusal. The exact-density molecular graph above succeeds with the state’s certified 24-operation tetrahedral group. Use the water input for the introductory regional integration example.

Open the same WFX inputs in the [interactive playground](https://ericcbrown.com/aim/playground.html). The example gallery shows [water and tetrahedrane](https://ericcbrown.com/aim/gallery/) with computed density and molecular topology.
