# aim (1.2.0) — Atoms in Molecules

> **Development branch.** This is unfinished work toward AIM 1.3.0. It is built on AIM 1.2.0, the latest
> release. For a finished version, use that release. To try this branch:
> `git clone --branch dev https://github.com/ecbrown/aim.git`, then follow the build steps below and, for a first calculation,
> "From nothing to a first analysis" in the manual.

Dirac–Maxwell atoms in molecules, developed and verified as AI-enabled research.

Eric C. Brown, Ph.D. (`ecbrown`).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25585518.svg)](https://doi.org/10.5281/zenodo.25585518) Cite AIM 1.2.0 as [doi:10.5281/zenodo.25677654](https://doi.org/10.5281/zenodo.25677654); the concept DOI [10.5281/zenodo.25585518](https://doi.org/10.5281/zenodo.25585518) always resolves to the latest version.

[GitHub 1.2.0 release page](https://github.com/ecbrown/aim/releases/tag/v1.2.0) · [GitLab 1.2.0 release page](https://gitlab.com/ecbrown/aim/-/releases/v1.2.0) · [Gitea 1.2.0 release page](https://git.ericcbrown.com/ecbrown/aim/releases/tag/v1.2.0) · [**All program qualification progress**](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/index.html) · [Manual and program guides](https://ericcbrown.com/aim/) · [Interactive gallery](https://ericcbrown.com/aim/gallery/)

**Background theory:** [QTAIM — foundational theory and derivations](https://ecbrown.github.io/QTAIM/) introduces the selector postulate, field-variational regional partitioning, and the Dirac–Maxwell foundations of AIM. Its [relativistic multicomponent selector page](https://ecbrown.github.io/QTAIM/flagship-h2p-hdp/) adds the adopted field Γ_MC^rel, the square of the four selector fields, and a comparison of basin interaction energies with MC-IQA.

[Analyze a WFX or WFN file in your browser](https://ericcbrown.com/aim/playground.html) to see its molecular graph and atomic basin properties and save an AIM-augmented WFX.

AIM is a portable **ISO C17 scientific library for Dirac–Maxwell atoms in molecules**, including and extending multicomponent QTAIM (MC-QTAIM). Its field-variational framework encompasses relativistic electronic states, quantum nuclei, electromagnetic fields, time-dependent dynamics, and spacetime topology. Each implemented observable and regional closure is verified according to the available state and operator data; general adaptive wavepacket and spacetime qualification remain research milestones. Embed `libaim` or the hosted `aim.h` and `aim.c` directly in your own application. The `aim` command-line program is a convenient frontend to the library. Supported interchange formats include WFX, AIM-H5 (`.aimh5`), and JSON. Researchers and software agents are welcome to develop their own features independently or contribute them upstream.

[<img src="https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion.gif" width="640" alt="Animation of four protons sharing one electron flying apart, with the peaks, bond, ring and cage points of the electron cloud and its spacetime critical points marked as they appear">](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion.mp4)

**An exploding molecule.** Four protons share one electron, which is not enough to hold them, and H₄³⁺ flies apart in about 7 femtoseconds. Peaks, bond, ring and cage points appear and vanish as the electron cloud changes. The magenta marks are spacetime critical points, where the density is stationary in space and in time. The film shows a QTAIM research calculation, not a run of this release, and its motion is a simplified model in which the protons separate evenly. [Watch the video](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion.mp4) · [See it as a spacetime diagram](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-spacetime.mp4) · [Render it yourself in Blender](https://ftp.ericcbrown.com/pub/QTAIM/h4-explode/h4-explosion-for-blender.zip) · [The calculation](https://ericcbrown.com/QTAIM/h4-explode/)

## Quick start: analyze a WFX file

With `aim` installed, take a WFX file from any compatible quantum chemistry program and run:

```sh
aim inspect molecule.wfx
aim run molecule.wfx --h5 molecule.aimh5 --json molecule.json --bie off --symmetry auto
aim verify --audit molecule.aimh5
```

The analysis writes the molecular graph and basin properties to `molecule.aimh5` and a machine-readable summary to `molecule.json`. The audit reports which checks passed and which observables remain unavailable. To request basin interaction energies, use `--bie auto` when the wavefunction supplies the required pair density and operator data.

A **Molden** file (`.molden`, `.molden.input`, or any file that begins `[Molden Format]`) from any program that writes one is read wherever a WFX is: `aim run molecule.molden --h5 molecule.aimh5 --bie off`. The importer tests the orbitals for orthonormality under the format's conventions, reports the convention that it used and refuses by name what it cannot represent (pseudopotentials and valence-only bases, charges beyond ±4, shells above h). A Molden file names no method, so the density, topology and basin populations are analyzed and the basin interaction energies are refused; for a Hartree–Fock determinant with integer occupations, `--declare-determinant hf` states that and enables them. See [CONVENTIONS.md](./CONVENTIONS.md), Molden Import and Its Convention Guard, for the conventions that were checked against files that PySCF, OpenMolcas, Dalton, NWChem, BAGEL, CP2K and Psi4 wrote and the ones that were checked only by construction.

The installation includes three ready-to-run wavefunctions: nonrelativistic water (`h2o.wfx`), finite-Gaussian 4C-DCB relativistic water (`h2o_4c_dcb.wfx`), and tetrahedrane (`c4h4.wfx`). For an installation under `/usr`, try:

```sh
aim_examples=/usr/share/aim/examples
aim run "$aim_examples/h2o.wfx" --h5 h2o.aimh5 --json h2o.json --bie off --symmetry auto
aim verify --audit h2o.aimh5
aim scene h2o.aimh5 --format svg --out h2o.svg
aim run "$aim_examples/h2o_4c_dcb.wfx" --h5 h2o_4c_dcb.aimh5 --json h2o_4c_dcb.json --bie off --symmetry auto
aim verify --audit h2o_4c_dcb.aimh5
aim scene "$aim_examples/c4h4.wfx" --df exact --format svg --out c4h4.svg
```

Water demonstrates full spatial basin analysis; `h2o_4c_dcb.wfx` demonstrates four-component `J0_space` topology and populations (`--bie off` runs in about 25 s on 4 threads; `--bie auto` invokes full `punctured_maxwell_field` integration and takes roughly an hour on 8 cores, while `--bie on --bie-partition topological_component_sum` runs in under a minute). Tetrahedrane demonstrates exact density topology and molecular graph generation; full regional integration is a more demanding calculation whose closure must be checked separately.

For a user installation under `$HOME/.local`, set `aim_examples="$HOME/.local/share/aim/examples"`. If pkg-config can locate the installation, use `aim_examples=$(pkg-config --variable=examplesdir aim)`. The [example reference](examples/wavefunctions.md) gives the method, basis, provenance and hashes for all three inputs.

[Install the standalone library and CLI](#already-have-your-qc-program-installed). The first full QC bridge qualification target for 1.1.0 is [ChronusQ](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/index.html#chronusq). [Follow all program qualification progress](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/index.html).

[Standalone capabilities and numerical controls](docs/notes/standalone-capabilities.md) describes the supplied state data, supported partitions and response routes, practical limits, and representative checked numerical examples.

[Reproducible scientific gallery](docs/notes/reproducible-gallery.md) provides the source inputs, interactive computed scenes, and commands for water, tetrahedrane, a relativistic DIRAC example, and the H₂⁺/HD⁺ joint and spacetime controls.

[Carbon 1s shifts of the fluoromethanes](docs/notes/core-level-shifts.md) shows why the shape of a basin matters and not only its charge. A model that keeps only the charge of the atom missed the limit set for it beforehand.

ChronusQ is the first integration target because its relativistic spinor methods, nuclear–electronic orbital calculations, field response, and real-time quantum dynamics provide complementary controls across the Dirac–Maxwell scope. openLOWDIN provides the any-particle multicomponent perspective, including quantum nuclei, positrons, muons, and other quantum species. These native capabilities guide AIM qualification; the rolling Zoo records the individual state and observable checks attained to date. [Chronus Quantum 1.0](https://pubs.aip.org/aip/aco/article/2/4/046102/3407942/Chronus-Quantum-1-0-A-unified-framework-for) · [openLOWDIN documentation](https://openlowdin.github.io/openLOWDIN_manual/).

| [Water · density contours and basin boundaries](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/) | [Tetrahedrane · critical points and paths](https://ericcbrown.com/aim/gallery/#tetrahedrane) |
| :--: | :--: |
| [<img src="https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/visuals/molecular-plane-b2.svg" width="400" alt="Verified upright RHF water basin section, density contours, gradient paths and interatomic boundaries">](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/lsdalton/h2o-rhf-631g-star/6c5c5930f678bd4da84c11a1e6afe734f21f2879eaaeb6fc434adfc58de20db9/) | [<img src="https://ftp.ericcbrown.com/pub/aim/latest/gallery/tetrahedrane.svg" width="400" alt="Computed tetrahedrane molecular graph and critical points">](https://ericcbrown.com/aim/gallery/#tetrahedrane) |
| Inspect the molecular-plane basin section of RHF water, or [explore bending and O insertion](https://ericcbrown.com/aim/gallery/#water). | Rotate the computed graph and toggle bond, ring and cage connections and density contours. |

AIM 1.1.0 computes the first atoms of the relativistic multicomponent selector Γ_MC^rel and qualifies ChronusQ as the first complete quantum-chemistry host. The other QC program bridges ship as previews pending their own qualification. Each integration receipt identifies what the host computed and what AIM read and analyzed. Where a case provides a matching observable, AIM independently computes its molecular value and checks that the regional decomposition closes to the native result. The [rolling QC Zoo](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/) publishes individually verified cases with exact source revisions, inputs, results, and checksums. Use the public [issues](https://github.com/ecbrown/aim/issues), [milestones](https://github.com/ecbrown/aim/milestones), and [project board](https://github.com/users/ecbrown/projects/1) for release and contribution tracking.

The QC exporters are useful on their own. Take a compatible molecular WFX to AIMAll, critic2, or Multiwfn and run the analysis there. For periodic fields, use a native grid format supported by your chosen analyzer. Keep the native checkpoint or AIM-H5 when the analysis needs state identities, extra RDMs, spinors, currents, or time-dependent data. [AIMAll input formats](https://www.aim.tkgristmill.com/readme.html) · [critic2 input formats](https://aoterodelaroza.github.io/critic2/softwarecompat/) · [Multiwfn input formats](https://www.umsyar.com/multiwfn/overview.html)

## Install AIM for your QC program

Start here if you want to use AIM with an existing calculation or build an AIM-enabled QC host. Install Git, CMake 3.20 or later, Ninja, a C17 compiler, and HDF5 development libraries. For an integrated host, install the usual dependencies from its program guide as well.

These commands apply to AIM v1.2.0. The published v0.0.4 release has its own build instructions. To obtain the same release from Gitea, substitute `git clone --branch v1.2.0 https://git.ericcbrown.com/ecbrown/aim.git` for the public clone.

### Already have your QC program installed?

Install the standalone AIM CLI, shared and static libraries, public headers, and hosted C17 distribution for use with your existing host exports.

Distribution maintainers can start with the [AIM package recipes](packaging/README.md) for Linux, macOS, BSD, and scientific computing environments. The recipes use the same standalone CMake install targets.

```sh
git clone https://github.com/ecbrown/aim.git
cd aim
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DAIM_ENABLE_HDF5=ON
cmake --build build --target aim_cli aim_static aim_hosted_bundle --parallel 8
cmake --install build --prefix "$HOME/.local"
"$HOME/.local/bin/aim" --version
```

Use the installed CLI from any directory with the [WFX quick start](#quick-start-analyze-a-wfx-file), or use the absolute path `$HOME/.local/bin/aim` if that directory is outside your `PATH`. For an existing AIM-H5 input, give it a different result filename.

### Build AIM together with your QC program

Choose **one** program in the tables below. Change the `QC=DIRAC` line to the value in its row. CMake selects the AIM-enabled host branch, builds it in an isolated directory, generates the hosted AIM bundle, and installs AIM to your user prefix. The host build target leaves the native QC test suite for an explicit request.

```sh
git clone https://github.com/ecbrown/aim.git
cd aim
QC=DIRAC
qc_slug=$(printf '%s' "$QC" | tr '[:upper:]' '[:lower:]')
aim_build="build-$qc_slug"
cmake -S . -B "$aim_build" -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DAIM_ENABLE_HDF5=ON "-DAIM_QC_${QC}=ON" -DAIM_QC_BUILD_JOBS=8
cmake --build "$aim_build" --target aim_cli aim_static aim_hosted_bundle --parallel 8
cmake --install "$aim_build" --prefix "$HOME/.local"
cmake --build "$aim_build" --target "aim_qc_${qc_slug}-build" --parallel 1
```

The installed CLI is `$HOME/.local/bin/aim`. The hosted `aim.h` and `aim.c` are in `$HOME/.local/share/aim/hosted/`. The integrated QC source and build stay in `$aim_build/_qc_repos/` and `$aim_build/qc_external/` respectively. Follow the host guide for its native launcher, optional installation, and export keywords. Use `cmake --build "$aim_build" --target "aim_qc_${qc_slug}" --parallel 1` only when you want the configured host verification step. Change the build job count for your machine.

External CMake projects can use the installed package targets. The selected AIM integer model and enabled legacy declarations are carried by the target interface:

```cmake
find_package(aim 1.2.0 EXACT CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE aim::aim)
# Use aim::aim_static when a static library is preferred and available.
```

`AIM_STATIC_TARGET_AVAILABLE` reports whether the installed package exports `aim::aim_static`. If AIM was built with fetched Reference-LAPACK, its static archive is installed, but the package does not export that target because the fetched build-tree LAPACK targets are not installed with AIM. The generated hosted pair is available at `${AIM_HOSTED_HEADER}` and `${AIM_HOSTED_SOURCE}` after `find_package` and carries its configured integer model.

When AIM is built with a static HDF5 library, its installed CMake package preserves that selection and resolves any ZLIB or libaec targets referenced by the HDF5 export. For a relocatable binary package that bundles HDF5, preserve the HDF5 development prefix under `${CMAKE_INSTALL_LIBDIR}/aim/hdf5-static/`, including its `cmake/`, `include/`, and `lib/` directories. Keep the HDF5 config, target files, headers, and archive together; the imported target paths are relative to the HDF5 config directory. The AIM package selects this bundled prefix unless the consumer sets `HDF5_DIR` or `HDF5_ROOT`. ZLIB and libaec development packages remain required when the bundled HDF5 link interface names those targets.

For non-CMake C clients linking the installed modular library manually, use the default ILP64 headers, or compile with `-DAIM_HOSTED_LP64=1` when AIM was configured with `-DAIM_INT_MODEL=LP64`. A legacy-literature-enabled build also requires `-DAIM_ENABLE_LEGACY_LITERATURE=1` for clients using the legacy API.

The CMake registry has 60 programs. Public `aim` branch links below were checked on 21 December 2026; the program guides describe host-specific dependencies, source licensing, supported exports, and current qualification. For a host awaiting publication, a permitted local checkout with its AIM integration branch can be selected at configuration using `-DAIM_QC_SOURCE_CACHE_DIR=/path/to/qc-checkouts` (the directory must contain the host repository name from [the CMake registry](cmake/aim_qc_programs.cmake)). If the host integration is unavailable, install standalone AIM and use supported existing exports.

**ChronusQ and the eight subsequent host campaigns**

| QC program and guide | Select in the commands | Host source |
| --- | --- | --- |
| [BAGEL](docs/notes/programs/bagel.md) | `QC=BAGEL` | [Public branch](https://github.com/ecbrown/bagel/tree/aim) |
| [ChronusQ](docs/notes/programs/chronusq.md) | `QC=CHRONUSQ` | [Public branch](https://github.com/ecbrown/chronusq/tree/aim) |
| [Dalton](docs/notes/programs/dalton.md) | `QC=DALTON` | [Public branch](https://github.com/ecbrown/dalton/tree/aim) |
| [DIRAC](docs/notes/programs/dirac.md) | `QC=DIRAC` | [Public branch](https://github.com/ecbrown/dirac/tree/aim) |
| [GRASP](docs/notes/programs/grasp.md) | `QC=GRASP` | Local development |
| [LSDalton](docs/notes/programs/lsdalton.md) | `QC=LSDALTON` | [Public branch](https://github.com/ecbrown/lsdalton/tree/aim) |
| [MADNESS](docs/notes/programs/madness.md) | `QC=MADNESS` | [Public branch](https://github.com/ecbrown/madness/tree/aim) |
| [openLOWDIN](docs/notes/programs/openlowdin.md) | `QC=OPENLOWDIN` | [Public branch](https://github.com/ecbrown/openLOWDIN/tree/aim) |
| [PySCF](docs/notes/programs/pyscf.md) | `QC=PYSCF` | [Public branch](https://github.com/ecbrown/pyscf/tree/aim) |

<details>
<summary>All other registered QC programs (51)</summary>

| QC program and guide | Select in the commands | Host source |
| --- | --- | --- |
| [ABINIT](docs/notes/programs/abinit.md) | `QC=ABINIT` | Check guide / local source |
| [ACE-Molecule](docs/notes/programs/ace_molecule.md) | `QC=ACE_MOLECULE` | Check guide / local source |
| [BigDFT](docs/notes/programs/bigdft.md) | `QC=BIGDFT` | Check guide / local source |
| [block2](docs/notes/programs/block2.md) | `QC=BLOCK2` | [Public branch](https://github.com/ecbrown/block2-preview/tree/aim) |
| [CHAMP](docs/notes/programs/champ.md) | `QC=CHAMP` | [Public branch](https://github.com/ecbrown/champ/tree/aim) |
| [CheMPS2](docs/notes/programs/chemps2.md) | `QC=CHEMPS2` | Check guide / local source |
| [COLUMBUS](docs/notes/programs/columbus.md) | `QC=COLUMBUS` | Check guide / local source |
| [CONQUEST](docs/notes/programs/conquest.md) | `QC=CONQUEST` | [Public branch](https://github.com/ecbrown/CONQUEST-release/tree/aim) |
| [CP2K](docs/notes/programs/cp2k.md) | `QC=CP2K` | [Public branch](https://github.com/ecbrown/cp2k/tree/aim) |
| [CPMD](docs/notes/programs/cpmd.md) | `QC=CPMD` | Check guide / local source |
| [DFTB+](docs/notes/programs/dftbplus.md) | `QC=DFTBPLUS` | [Public branch](https://github.com/ecbrown/dftbplus/tree/aim) |
| [DFT-FE](docs/notes/programs/dftfe.md) | `QC=DFTFE` | Check guide / local source |
| [DFTK.jl](docs/notes/programs/dftk.md) | `QC=DFTK` | [Public branch](https://github.com/ecbrown/DFTK.jl/tree/aim) |
| [ElemCo.jl](docs/notes/programs/elemco.md) | `QC=ELEMCO` | [Public branch](https://github.com/ecbrown/ElemCo.jl/tree/aim) |
| [Elk](docs/notes/programs/elk.md) | `QC=ELK` | Check guide / local source |
| [ERKALE](docs/notes/programs/erkale.md) | `QC=ERKALE` | [Public branch](https://github.com/ecbrown/erkale/tree/aim) |
| [eT](docs/notes/programs/et.md) | `QC=ET` | Check guide / local source |
| [exciting](docs/notes/programs/exciting.md) | `QC=EXCITING` | Check guide / local source |
| [Fermi.jl](docs/notes/programs/fermijl.md) | `QC=FERMIJL` | Check guide / local source |
| [FLEUR](docs/notes/programs/fleur.md) | `QC=FLEUR` | Check guide / local source |
| [Forte](docs/notes/programs/forte.md) | `QC=FORTE` | Check guide / local source |
| [GAMESS](docs/notes/programs/gamess.md) | `QC=GAMESS` | Check guide / local source |
| [GPAW](docs/notes/programs/gpaw.md) | `QC=GPAW` | Check guide / local source |
| [GQCP](docs/notes/programs/gqcp.md) | `QC=GQCP` | Check guide / local source |
| [JDFTx](docs/notes/programs/jdftx.md) | `QC=JDFTX` | Check guide / local source |
| [MOPAC](docs/notes/programs/mopac.md) | `QC=MOPAC` | Check guide / local source |
| [MPQC](docs/notes/programs/mpqc.md) | `QC=MPQC` | Check guide / local source |
| [MRChem](docs/notes/programs/mrchem.md) | `QC=MRCHEM` | Check guide / local source |
| [NECI](docs/notes/programs/neci.md) | `QC=NECI` | Check guide / local source |
| [NWChem](docs/notes/programs/nwchem.md) | `QC=NWCHEM` | Check guide / local source |
| [Octopus](docs/notes/programs/octopus.md) | `QC=OCTOPUS` | Check guide / local source |
| [OpenMolcas](docs/notes/programs/openmolcas.md) | `QC=OPENMOLCAS` | Check guide / local source |
| [OpenQP](docs/notes/programs/openqp.md) | `QC=OPENQP` | Check guide / local source |
| [Psi4](docs/notes/programs/psi4.md) | `QC=PSI4` | Check guide / local source |
| [PyBERTHA](docs/notes/programs/pybertha.md) | `QC=PYBERTHA` | [Public branch](https://github.com/ecbrown/pybertha/tree/aim) |
| [PySCF-CNEO](docs/notes/programs/pyscf_cneo.md) | `QC=PYSCF_CNEO` | [Public branch](https://github.com/ecbrown/pyscf-cneo/tree/aim) |
| [Qbox](docs/notes/programs/qbox.md) | `QC=QBOX` | Check guide / local source |
| [QCMaquis](docs/notes/programs/qcmaquis.md) | `QC=QCMAQUIS` | [Public branch](https://github.com/ecbrown/qcmaquis/tree/aim) |
| [QMCPACK](docs/notes/programs/qmcpack.md) | `QC=QMCPACK` | Check guide / local source |
| [Quantum Package 2](docs/notes/programs/qp2.md) | `QC=QP2` | Check guide / local source |
| [Quantum ESPRESSO](docs/notes/programs/q_e.md) | `QC=Q_E` | [Public branch](https://github.com/ecbrown/q-e/tree/aim) |
| [Serenity](docs/notes/programs/serenity.md) | `QC=SERENITY` | Check guide / local source |
| [SIESTA](docs/notes/programs/siesta.md) | `QC=SIESTA` | Check guide / local source |
| [SIRIUS](docs/notes/programs/sirius.md) | `QC=SIRIUS` | Check guide / local source |
| [SlowQuant](docs/notes/programs/slowquant.md) | `QC=SLOWQUANT` | [Public branch](https://github.com/ecbrown/SlowQuant/tree/aim) |
| [SPARC](docs/notes/programs/sparc.md) | `QC=SPARC` | [Public branch](https://github.com/ecbrown/SPARC/tree/aim) |
| [tblite](docs/notes/programs/tblite.md) | `QC=TBLITE` | Check guide / local source |
| [TurboRVB](docs/notes/programs/turborvb.md) | `QC=TURBORVB` | Check guide / local source |
| [VeloxChem](docs/notes/programs/veloxchem.md) | `QC=VELOXCHEM` | [Public branch](https://github.com/ecbrown/VeloxChem/tree/aim) |
| [xtb](docs/notes/programs/xtb.md) | `QC=XTB` | Check guide / local source |
| [ReSpect](docs/notes/programs/respect.md) | Standalone AIM | Local-output route; obtain the QC program under its own license |

</details>

For a development or source-level contribution, see [the contributor guide](docs/qc-contributing.md). Each integration preserves its host's license and documents the WFX, AIM-H5, and in-process routes separately.

## Scientific Scope

Legacy QTAIM established the clamped-nucleus, non-relativistic Born–Oppenheimer scalar density zero-flux condition $\nabla\rho\cdot\mathbf{n}=0$. `aim` places regional stationary partitioning on field-variational footing across four-component relativistic Dirac–Maxwell densities ($J^0 = \psi^\dagger\psi$, Coulomb/Gaunt/Breit `BIE`), non-Born–Oppenheimer multicomponent systems (`MC-AIM` via $\Gamma_{\mathrm{MC}}$), persistent-homology superbasins (`/approx_density/persistence`), external and time-dependent electromagnetic fields, AIM-guided GASSCF active-space selection (`aim gasscf`), and periodic solids—treating the stationary Born–Oppenheimer limit as one well-verified limit within a unified variational formulation.

- The manual, standalone QC program guides, live WASM playground, and benchmark provenance are on [the AIM website](https://ericcbrown.com/aim/). [GitHub Pages](https://ecbrown.github.io/aim/) and [GitLab Pages](https://ecbrown.gitlab.io/aim/) mirror the site.
- The [Gitea project](https://git.ericcbrown.com/ecbrown/aim) hosts the signed development branches, pull requests, and mirrored site source. The [asset site](https://ftp.ericcbrown.com/pub/aim/) serves the manual PDF, wavefunction files, and test Zoo artifacts.
- Foundational derivations, proofs, and theoretical discussions are maintained at [ecbrown/QTAIM](https://github.com/ecbrown/QTAIM) (`https://ericcbrown.com/QTAIM/`), with the full historical `QTAIM` source tree preserved on Gitea while GitHub and GitLab mirror the webpage edition cleanly.
- [`QTAIM.wl`](https://github.com/ecbrown/QTAIM.wl), a Wolfram Language package begun in 2021, was the incubator for the basin integration in AIM: a point belongs to the atom that its path of steepest ascent reaches, the path is followed with an Adams method, and it stops at the beta spheres. The QTAIM project then worked out the report of a density maximum missing from the list, the fields of the punctured Maxwell energy, and interatomic surfaces by Chebyshev–Fourier collocation. Both are listed under `references` in [CITATION.cff](CITATION.cff).

## v0.0.4 Release Scope and Qualification

The v0.0.4 qualification scope is the general canonical scalar and four-component basin-interaction-energy routes, verified native integral/libcint and finite-basis atomic/FCI controls, the symmetry foundation, bounded H4 experimental anchors and spatial DVR, the verification harness, and the rolling AIM Test Zoo. Individual receipts state which operator, basis, state, and observable they qualify; native finite-basis controls do not certify every host solver or relativistic regime.

The H4 anchors remain explicit about their limits. `c_h4_coulomb_explosion` records the experimental one-electron H4^3+ Coulomb-explosion anchor: a Td-symmetric one-dimensional breathing Born–Huang density, not a native adaptive quantum packet. That test also checks native clamped one-electron controls and a static clamped H4^2+ finite-basis FCI control. `c_h4_fedvr_internal` covers the scalar spatial Coulomb and Td A1 controls; `c_h4_fedvr_ladder_internal` and `c_h4_fedvr_physical_ladder_internal` keep h/p and compact physical-scale ladders separate. The adaptive physical packet is registered separately as `c_h4_fedvr_packet_internal` and requires `AIM_RUN_EXPERIMENTAL=1` plus `AIM_RUN_H4_PACKET=1`; it retains its own residual, time, and mesh convergence assertions and is not counted as qualified by the spatial controls.

Full nonlinear HF/GASSCF/KR qualification, complete relativistic atomic spectra, adaptive nuclear packet/EM/spacetime qualification, and sparse linear-scaling QC remain outside the v0.0.4 release scope.

## Release scope

AIM 1.0.0 is a standalone scientific library of validated algorithms for analyzing WFX and AIM-H5 wavefunctions, with a CLI frontend and hosted distribution. Use the library directly from your own software or run the CLI against a compatible wavefunction. Researchers and software agents can implement or extend features in their own code using the scientific contracts, C17 implementation, and test fixtures as references. Upstream contributions are welcome.

AIM 1.0.0 provides the standalone scientific library with its CLI frontend. The release scope is native analytic second-order HF, fully coupled CI/orbital state-averaged GASSCF including mixed multiplicities and supported Kramers-restricted regimes, full spatial and appropriate double-group symmetry, representative matched finite-basis and isotope controls, representative independent ChronusQ state and observable comparisons, and measured adaptive scalar/four-component BIE performance. It also requires stable documented public APIs and file formats, working installation, curated verification, portability checks and a signed release.

AIM 1.1.0 adds the basins of the relativistic multicomponent selector Γ_MC^rel (`aim mc`), the coupled-cluster pair density for the basin interaction energies, and [ChronusQ qualification](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/index.html#chronusq): the native test inventory with independent AIM analysis, WFX/AIM-H5 parity, operator and regional closure, and in-process integration. The remaining four-component water states, the multicomponent host fixes, and the theory-cell stamp follow in 1.1.1.

AIM 1.1.1 is a fixes release on 1.1.0: it certifies lowest and axial symmetric SCF states and symmetric GASSCF solves, raises the GASSCF spin-block determinant cap to 8192 with correlated annulene pi spaces, reuses a bounded integral store, adds WFX reconstruction and theory-cell stamps, splits the Keith–Bader–Oviedo corpus into parallel CTest pieces, and ports the test suite to macOS.

AIM 1.2.0 completes all four corners of the selector square (ρ, Γ_MC, J⁰, Γ_MC^rel) as working static and response physics: it adds canonical multicomponent basin interaction energies (`aim mc --bie`, `punctured_maxwell_mc_field`), the walled-off MC-IQA literature comparator (`include/aim/legacy.h`), the fast exact four-component transition-field engine with double-double verification and the certified axial-meridian cubature route (closing all-electron Dyall v2z 4C-DC AuH), magnetic coupled-perturbed state-averaged GASSCF with London orbitals, Ky-Fan ensemble / Eisenstat–Walker GASSCF convergence for D₃h CH₃, Ih C₂₀ named Jahn–Teller refusal and C₂₀²⁺ / ¹H_g states, STO-3G C₂v pyridine aromaticity, polyatomic DIRAC-NEO water and HCN coverage, the Molden importer with convention guard, and parallelized manual/series/scene/gallery build pipelines.

## Quick Build & Verification

To run a full native test suite and contribute a fix, [pick a host and copy its two commands](docs/qc-contributing.md).

```bash
cmake -S . -B build -G Ninja -DAIM_ENABLE_MANUAL=ON
cmake --build build -j 8
tools/run_ctest.sh build -L '^quick$' --output-on-failure
```

- Developer builds automatically select `ccache` as `CMAKE_C_COMPILER_LAUNCHER` when installed (`-DAIM_USE_CCACHE=OFF` to disable). The runtime `AIM_TEST_THREAD_COUNT` and `AIM_TEST_BLAS_THREAD_COUNT` budgets default to `min(8, CPUs)`. Tests use their designated parallel pool and keep the inactive pool serial. The launcher schedules one case at a time by default; `AIM_CTEST_JOBS` overrides scheduling. Normal verification uses automatic symmetry, with explicit C1 reserved for small parity tests and suspected symmetry defects.

- Single-file drop-in ISO C17/C++17 hosted distribution generated out-of-source at `build/hosted/{aim.h,aim.c}` (`tools/bundle_hosted_aim.cmake`).
- The 60 alphabetical `AIM_QC_<PROGRAM>` CMake toggles are in `cmake/aim_qc_programs.cmake`. For integration development, `tools/run_qc_cmake_queue.sh` defaults to standard **DIRAC**. The queue runs one native test case at a time. `--jobs` sets build parallelism, and `AIM_CTEST_JOBS` can override the CTest and Meson case count. `--all-programs` includes every source-based host. ReSpect is registered for future local-output qualification.
- The CLI exposes magnetic response, state interaction, McMurchie–Davidson one-electron integrals, and regional active-space selection through `aim magnetic`, `aim transition`, `aim integrals`, and `aim gasscf`. The integral inventory distinguishes implemented operations from provider capabilities.
- MIT-licensed ISO C17 static linter (`aim_lint`, `ctest -R c_lint`), `.clang-tidy`, native MIT Emacs `etags` (`aim_etags` -> `TAGS`, `ctest -R c_etags`), and `.dir-locals.el` (`compile_commands.json` + `clangd`/`eglot`).
- GNU GLOBAL (`aim_gtags`) and the [developer reference](docs/notes/developer-reference.md) provide source navigation, build, verification and installation commands.
- Renameable CLI/library targets (`-DAIM_CLI_NAME=<name>`, `-DAIM_LIB_NAME=<name>`), all-CPU default execution with explicit `--cpus`/`-j` controls, `.wfx`/`.xyz` QC driving (`aim compute`), stdio `aim mcp`, and the loopback HTTP summary server `aim serve`.
- Continuous cross-BSD verification across `aim_freebsd`, `aim_openbsd`, `aim_netbsd`, and `aim_dragonflybsd` KVM virtual machines via `cmake/aim_bsd_vms.cmake`.
- See [CONVENTIONS.md](./CONVENTIONS.md) for mathematical conventions, sign/unit definitions, exceptions ledger, and host sync contracts.

## Licensing

AIM is free software distributed under the [MIT License](./LICENSE). [Text, figures, and visualizations](./LICENSE-CONTENT.md) are distributed under CC BY 4.0. Quantum chemistry host programs retain their own licenses and notices. The hosted AIM files include the MIT notice for inclusion in those programs.
