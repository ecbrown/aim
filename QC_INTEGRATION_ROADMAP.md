# Quantum chemistry integrations for AIM

Develop each integration on the maintainer's `aim` branch, with the official solver repository as `origin`.
Keep the official Git history so later upstream changes can be merged and checked against the same native-state controls.

AIM 0.0.1 is a standalone release. AIM 0.0.2 is the core release of the library and CLI: every external QC bridge ships with it as a preview. Additional programs follow as their acceptance cases pass. Apply the [native-state and observable acceptance criteria](HOST_SYNC_SPEC.md) to each case. AIM 0.0.4 prioritizes the independently verified native electronic-structure, atomic spectra and response, full symmetry and regional field methods. Representative matched external calculations remain independent scientific controls. AIM 1.0.0 qualifies the standalone scientific library and CLI with representative matched ChronusQ controls as independent evidence. AIM 1.1.0 is the complete ChronusQ host qualification milestone, including the configured native test inventory and independently qualified WFX, AIM-H5 and in-process pathways. The 1.0.0 native AIM gates include analytic second-order HF, fully coupled CI/orbital state-averaged GASSCF and supported mixed-multiplicity/Kramers-restricted regimes, full spatial and appropriate double-group symmetry, representative finite-basis/isotope controls, and measured adaptive scalar/four-component BIE performance. Complete host qualification of LSDalton, MADNESS, Dalton, standard DIRAC, openLOWDIN, PySCF, BAGEL and GRASP moves to subsequent releases, together with the full H–Og campaign. Preserve existing signed source, verified receipts and rolling Zoo publication; continue later host campaigns in bounded batches after the current release gates have priority. Bind each complete integration acceptance to the exact signed core and host revisions. Native regional electric and magnetic response in 1.0.0 requires matched analytic controls within the supported closed-shell RHF and one-electron domains, together with the separately scoped coupled SA-GASSCF and KR operator-response controls. General correlated, open-shell and time-dependent regional polarizability and susceptibility are a subsequent research milestone. The 1.0.0 representative ChronusQ controls must retain exact state/operator provenance, dual-format readback where supplied, raw density and supported regional closure, explicit refusal for unavailable observables, and independent native comparisons. Complete ChronusQ inventory and remaining host integration work proceed in parallel for 1.1.0, with the native release gates taking priority on shared compute lanes.

The AIM 1.1.0 campaign covers the complete configured native test inventory of ChronusQ and independent AIM analysis of every eligible archived state. Deduplicate only exact byte-identical WFX/AIM-H5 state pairs and retain each associated configured native selector in the inventory. Require both file-route readbacks and matching state identity where both formats are available, topology and raw population closure for supported densities, and independent AIM molecular and regional energy closure to the native operator wherever the state supplies the necessary pair density and operator data. Preserve explicit inapplicability or unresolved refusal for unavailable observables, diagnose and correct unexpected AIM defects, and verify the optional in-process bridge independently. Apply the same coverage and evidence contract to each subsequent host qualification. Keep the exact native registration or selector, source/build identity, execution status, elapsed time, native-state export eligibility, independent AIM analysis and closure status, and associated Zoo entry in a resumable ledger. Run each executable native test in bounded batches with the agreed symmetry and worker policies. Record a specific reason and scope for any justified skip, unavailable dependency, redundant invocation, unsupported model or refusal. An unexpected native failure remains open until diagnosed; continue independent cases while fixing the affected path. Inventory records also cover library, parsing and other nonphysical tests, with wavefunction analysis marked inapplicable when no state exists. For each eligible physical state, retain the exact native WFX and AIM-H5 exports, native checkpoint or native numerical representation, the machine-readable execution and provenance receipt, and the independently produced AIM result JSON and result AIM-H5. Record each artifact digest and format eligibility; when a representation cannot supply WFX or an observable cannot be analyzed, preserve the native representation and explicit outcome without synthesizing a substitute wavefunction or numerical result. Publish verified physical states, downloadable permitted artifacts and scoped test outcomes in the program-separated rolling Zoo as the campaign progresses, preserving licensing and keeping test inputs and host source separate. A test count or native PASS alone establishes neither AIM coverage nor operator closure.

The rolling Zoo test inventory uses `aim.zoo.test-inventory.v1` JSON snapshots with one row per configured selector, pinned host registration and build identities, and append-only native events. `tools/merge_aim_zoo_test_inventory.sh` adds validated event records to a prepared inventory, retaining unmatched events separately and refusing event-ID conflicts. Legacy outcomes without receipt provenance use `UNVERIFIED`. Publish with `tools/publish_aim_zoo_test_inventory.sh INVENTORY.json PRIVATE_EVIDENCE.json DOWNLOAD_ROOT`; the private evidence file is a local JSON array of `{ "sha256": "...", "path": "/absolute/local/file" }` records. The publisher hashes each local evidence file and requires every configured PASS receipt plus its test-binary or build-evidence digest to match an entry. It does not copy the evidence manifest or its local paths into the public snapshot; public events retain only pinned hashes and status fields. The renderer validates event history/latest status, rejects unsafe path fields, escapes rendered values, and publishes a searchable HTML view. The publisher also requires all linked immutable case pages to exist and creates a checksum-bound immutable revision under `zoo/rolling/test-inventory/revisions/`; the stable inventory index links to the latest snapshot. Optional atomic campaign targets can instead be linked from their separate catalog and must not be presented as PASS without evidence.

The openLOWDIN precursor at signed host revision `571fca18eba088180cc0a20be38450e96602d997`, built with AIM `bee8e0c5dad28ef71b6c987b3057a0017b4cd357`, passed its clamped RHF water and H₂⁺ NEO-HF reference cases and emitted both WFX and AIM-H5 archives. The matched AIM lab-frame product-state calculation with cc-pVDZ/prot-sp-iso, proton masses 1836.1526734300 and centers at ±1 bohr gave −0.51281325011451651 hartree, within `6.52e-12` hartree of the native H₂⁺ energy. This is a finite-basis product-state energy control. For water, independent WFX and AIM-H5 BIE-off readbacks certified C2v and agreed per basin to roundoff. The raw population deficit `2.27382e-4` meets the audit tolerance `0.005`, with the run parameter `1e-4` recorded separately. Pair-data usability after readback and regional energy closure remain open. The joint-manifold, conditional, spacetime and correlated-energy controls remain separate requirements for multicomponent qualification. The next openLOWDIN discriminators are independent native species density and analytic-jet comparisons for H₂⁺, a positron density-grid comparison (`HCOOPs.HF.densOrbCube`), and correlated positronium hydride (`PsH.FCI-DZ`) within the available rank coverage. Follow with positive and negative muon states, isotopic nuclear mass controls (`CHDTHemu.massTest`), and explicitly modeled neutral-helium and quantum-oscillator cases. Preserve stable species and exchange identities, finite masses, signed charges, quantum/classical roles, spin/statistics, number and pair contractions, and interaction kernels. Use the same species-indexed number-density machinery for each particle, retain the mass-weighted nonrelativistic MC-QTAIM selector, and verify mixed-species operators independently. Annihilation, decay, functional and external-potential terms require distinct model evidence. Inspect actual exported rank coverage for every case before claiming joint or regional pair observables.

The ChronusQ scalar RI/Cholesky controls at `f12e83eca3b100cf82dbe110be1e5472d87497e7` passed the selected native tests and wrote state exports. The exporter withholds the native energy-term decomposition for the approximate two-electron operator. The file-level approximation record and independent state/operator verification are still required before energy qualification.

The complete neutral-atom H–Og comparison with DIRAC, GRASP and AIM analysis is a subsequent release campaign. Existing verified atomic cases remain part of the rolling Zoo; representative finite-basis atomic and isotope controls remain in the AIM 1.0.0 native gate. Execute all 118 elements in sequence at a practical all-electron clamped-nucleus mean-field reference rung, using Dyall v2z for DIRAC and native numerical radial spinors for GRASP. Use the common static point-nucleus Dirac–Coulomb model for the first direct numerical comparison, with the same configuration-average occupations. Conventional finite nuclear models remain separately identified controls, particularly when relevant for heavy-element chemistry. Record any nuclear-model or state-averaging difference explicitly and assess its effect before interpreting energy or density differences as basis-representation errors. Validate native convergence, state and electron count, radial density and normalization, and AIM readback/comparison for each element; a refusal or missing case remains open. Hydrogen and helium provide independent analytic and finite-basis controls. Preserve the actual large and small radial spinor components, quadrature, angular-state identity, and operator and RDM coverage. Representative correlated and spectral controls establish additional supported capabilities, while comprehensive high-Z spectra, recoil, QED and other corrections are separate research work. MADNESS joins the atomic reference campaign as the third independent representation, with adaptive multiwavelets for matched one-electron or mean-field H and He controls where the native operator and field support are verified. Any Gaussian export requires separate fit verification. Qualify the native states and data paths independently before comparing them. See the [GRASP integration note](docs/notes/programs/grasp.md).

The proposed subsequent periodic host focus is CP2K, Quantum ESPRESSO and Elk. Establish the shared periodic density and cell conventions, native mesh and reciprocal-space metadata, and raw zero-flux basin closure. Use the matched periodic and molecular controls listed below to distinguish all-electron, pseudopotential and GAPW representations. Preserve native WFX interoperability where the representation supports it, and use AIM-H5 or the native density interface for representation-specific periodic data. Advance each host's exact export, independent readback and in-process pathways separately. ChronusQ is the AIM 1.1.0 host release gate; molecular and relativistic qualification of the other prepared hosts follows in later releases. The [remaining QC inventory](REMAINING_QC.md) ranks the other registered hosts by additional scientific coverage and includes a first discriminating qualification for each. Its subsequent release assignments are provisional.

| Solver | First qualification | Export and state evidence |
| --- | --- | --- |
| [NWChem](https://github.com/nwchemgit/nwchem) | All-electron water SCF, followed by a separate ECP case. | Start with [AIMFILE](https://github.com/nwchemgit/nwchem/wiki/Properties). Check WFX against the matching native density and record whether an ECP export includes electron-density functions for its removed core. |
| [Octopus](https://gitlab.com/octopus-code/octopus) | One field-driven molecule with a moving interatomic surface. | Save time-resolved native density and current, the initial state and driving field, the grid and boundaries, and the current convention. Archive the moving surface, cap terms, fluxes and sources with the integrated balance. |
| [ChronusQ](https://github.com/xsligroup/chronusq_public) | Compare a matched four-component molecular state with DIRAC. | Export the native spinor 1-RDM or equivalent natural spinors. Check component order, large and small components, normalized trace, picture change where applicable, and pointwise \(J_e^0\). DCB qualification also requires state-bound full-current Gaunt and retardation metadata plus matching native energy terms; the qualification exporter has provisional full-current and energy-manifest support, with complete native inventory and independent verification still required. |
| [BAGEL](https://nubakery.org/user-manual.html) | A compact correlated four-component root with an independently checked molecular energy and regional BIE closure. | Retain the Hamiltonian, nuclear model, large and small components, selected root, and matching pair tensor. Check the active and inactive orbital mapping before evaluating the regional operator. |
| [PyBERTHA](https://github.com/BERTHA-4c-DKS/pybertha) | A four-component Dirac–Kohn–Sham state with native density and current controls. Extend to explicit time slices for a driven calculation. | Retain the native BERTHA runtime identity, state or time, spinor basis, density matrix, and Cartesian current convention. Check moving-boundary terms separately wherever worldtube closure is evaluated. |
| [PySCF](https://pyscf.org/user/index.html) | A four-component Dirac–Hartree–Fock control and a correlated four-component root where its matching pair tensor is available. | Compare the native spinor density with WFX and AIM-H5. For correlated BIE, retain the selected spinor 1-RDM and complete 2-RDM or an exact inactive/active reconstruction. Check AIM molecular and regional expectations against the corresponding native operator. |
| [MADNESS](https://doi.org/10.1137/15M1026171) | Use H₂ as a symmetry check and LiH to compare atom populations from the same converged multiresolution state. | Pass the native multiwavelet density and derivatives to AIM. Verify attractors, the bond path, the interatomic surface and raw population closure against the native density integral. Compare native Mulliken, Löwdin and IAO populations with AIM basin populations using the same state. Record projection bases, spilling and available operator data. |
| openLOWDIN | Clamped RHF water and the matched lab-frame H₂⁺ nuclear–electronic HF product state, followed by correlated multicomponent states. | Verify electronic and nuclear species, particle masses and charges, basis identities, selected state and rank-specific RDM coverage. Keep the WFX, AIM-H5 and in-process routes separately qualified. Check native expectations against matched AIM calculations, and require the four-object multicomponent reporting and independent regional closure for the supported pair operators. |
| [QCMaquis](https://scine.ethz.ch/download/qcmaquis) | H₂ in CAS(2,2), with full configuration interaction as the reference. | Check the selected DMRG state's 1-RDM, 2-RDM and energy, and report raw AIM BIE closure. |
| [ElemCo.jl](https://elem.co.il/) | Julia-scripted H₂ density-fitted Hartree–Fock. | Verify the native WFX with AIM topology and population closure. Follow with a Julia-driven comparison of two-determinant distinguishable cluster and a matched correlated reference. Partition the corresponding pair density when the state and operator data are available. |
| [LSDalton](https://dalton.gitlab.io/daltonprogram.org/features/) | Ground-state RHF water. | Check the directly analyzed density, critical points, population closure and native file export. The local-correlation program is a later test of how far AIM basin contributions extend. |
| [ReSpect](https://respectprogram.org/program.html) | `0.0.2+` local-output qualification for a four-component molecular calculation, followed by a matched NMR or EPR observable when its operator data are available. | Start from the native state and density output of a licensed local installation. Preserve the Hamiltonian, nuclear model, basis and density convention. The upstream [binary distribution terms](https://respectprogram.org/download.html) govern access. |
| [CNEO PySCF](https://github.com/theorychemyang/pyscf) | A shared-proton control with independently checked electronic and proton densities. | Export a WFX for the electronic sector and bind it to the native, separately normalized nuclear density matrices and their bases. Preserve species and isotope labels, masses, and the precise weighting used to construct the AIM field. |
| [Elk](https://elk.sourceforge.io/) | `benchmark_fcc_au`, an all-electron FP-LAPW PBE state of fcc gold. | Check the cell, grid, native electron count, periodic seams and basin closure. Compare core and valence conventions explicitly in the Quantum ESPRESSO comparison. |
| [Quantum ESPRESSO](https://gitlab.com/QEF/q-e) | `h2_hscv_pbe_gamma_periodic`, a periodic supercell field check. Use matched fcc Au for the subsequent comparison with Elk. | Preserve the plane-wave density, pseudopotential, cell, k-point weights, occupations and cutoffs. Verify native-to-AIM mesh mapping and raw population closure before comparing different core treatments. |
| [CP2K](https://www.cp2k.org/) | `QS/regtest-aim/h2p_asym.inp`, a molecular GAPW calculation of H₂⁺. | Compare WFX and AIM-H5 readback, verify the one-electron density and regional closure, and record the native energy and its functional. Use matched positions, velocities, and native fields for the later trajectory comparison. |
| [Psi4](https://github.com/psi4/psi4) | Start with an H₂ FCI root in a small basis, then qualify a coupled-cluster density. | Export WFX from the chosen native 1-RDM or its natural orbitals and occupations. Preserve its relaxation convention, orbital ordering and metric. Check it against the solver's pointwise density. |

## Release plan after 1.2.0

A capability is listed here as planned work, not as a result.

### 1.3.0: everyday molecules with PySCF, and the host programs

Most users have a Born–Oppenheimer wavefunction from a standard program and a chemical question. This release is for them: worked examples of ordinary molecules that start from PySCF.

*Examples.* The worked examples each have a short PySCF script, one `aim` command, a figure, a table of the numbers, a short explanation of how to read them, and a test that keeps the numbers current. The comparison rows use the same script and command and appear together in one table for each question. All of these molecules are closed-shell and use restricted Hartree–Fock (RHF) in one common basis set, the uncontracted Dyall valence double-zeta basis (Dyall v2z), so that the numbers can be compared; acetate is also checked with diffuse functions.

| Question | Worked examples | Comparison rows |
|---|---|---|
| Single, double and triple bonds, conjugation | ethane, ethene, ethyne | methane, propane, 1,3-butadiene |
| Aromatic bonds | benzene | naphthalene |
| Strained rings and cages | cyclopropane, tetrahedrane | cyclobutane, cubane |
| Carbon and oxygen | methanol, acetic acid | dimethyl ether, formaldehyde, acetone, methyl acetate |
| Carbon and nitrogen | formamide | methylamine, acetonitrile, nitromethane |
| Sulfur | | methanethiol, dimethyl sulfoxide |
| Halogens: the charge of carbon as fluorine is added | CH₃F, CH₂F₂, CHF₃, CF₄ | CH₃Cl |
| Heterocycles | pyridine, pyrrole | furan, thiophene, imidazole |
| Donating and withdrawing groups on benzene | phenol | aniline, fluorobenzene, nitrobenzene |
| Organic ions | | acetate, methylammonium |
| Hydrogen bonds | malonaldehyde, water dimer | formic acid dimer |
| Familiar molecules | glycine, caffeine | uracil, aspirin |
| Ionic or covalent? | LiF, HF, N₂ | |
| Dative bond | H₃N–BH₃ | |
| Is there a boron–boron bond? | diborane | |
| Does the basis set matter? | water in the Dyall sets v2z, v3z and v4z | |
| A wavefunction from another program | Molden files, for example from ORCA | |

*Does the choice of the atoms matter?* The atoms come from a postulate, so its effect is measured. One table gives the charges, the basin energies and the positions of the interatomic surfaces for the same molecules with four fields: the density $\rho$, the Dirac density $J^0$, the Gordon field and $\Gamma_{\mathrm{MC}}^{\mathrm{rel}}$. It runs from the hydrogen molecules, where the nuclei move most, to heavy atoms, where the electrons are fastest, with ordinary organic molecules between them. The text says where the four agree, to how many digits, and where they do not.

*The error bar of a charge.* The integration error is not the uncertainty of a charge. A second table gives the change of the charges and basin energies with the basis set (Dyall v2z, v3z, v4z), with the functional (Hartree–Fock and several common functionals) and with the geometry, and each worked example names the size to expect.

*Does a group stay the same?* The transferability of atoms and groups was the strongest argument for atoms in molecules. One table follows the methyl and methylene groups through methane, ethane, propane and butane, and the methyl group into methanol, methylamine, methanethiol, acetone and methyl acetate: charge, energy, volume and, where it is available, the interaction energy with the rest of the molecule. The spread along the alkanes and the shift beside a hetero atom are given as numbers, for more than one selector.

*The same molecules in other programs.* critic2 and Multiwfn read the wavefunctions of the examples, and their charges, critical points and electron counts from the density $\rho$ stand beside those of AIM, with the settings and the integration error of each program. The first case, water in Dyall v2z, gives oxygen 9.17300 electrons in critic2 and 9.17299 in AIM. AIM's own WFX files carry the sections that both programs require (CONVENTIONS.md 4.2). The writers of the host programs are checked the same way, by opening files of each in both programs. On 27 December 2026 this led to changes in six of them: ChronusQ, DIRAC and ElemCo.jl compute the virial ratio from the orbitals that they write (DIRAC had written 2.0 for every state), and QCMaquis, openLOWDIN and the HDF5 converter of Dalton write the nuclear names. Multiwfn still refuses, with reason, files without orbital energies (natural orbitals of correlated states), relativistic files of DIRAC, whose kinetic energy is not that of $-\tfrac12\nabla^2$, and files of MADNESS, whose energy belongs to the multiwavelet orbitals and not to their Gaussian projection. The main case is the series of the halomethanes in Dyall v2z: methane, CH$_3$F, CH$_2$F$_2$, CHF$_3$ and CF$_4$, and the same series with chlorine; CH$_3$Br follows if the time allows. The programs read one wavefunction file per molecule. All three programs are compared on the critical points and the values of the density there, which need no integration. Atomic populations are compared only with a method that refines itself where the atoms meet, because a fixed grid only shows its own spacing. The one such method of critic2, QTREE, takes crystals and refuses molecules, so it is compared with AIM on a crystal, at successively deeper levels until the populations settle; for the halomethanes the second method is AIM's own assignment of points by steepest ascent.

*Contact with experiment.* Where a measurement can be found, it stands beside the number that the wavefunction gives: dipole moments, bond dissociation energies beside the interaction energies, and densities from X-ray diffraction. A total, such as a dipole moment, tests the wavefunction and not the choice of the atoms, because every partition has the same sum, and the text says which of the two each comparison tests.

*Atoms in a reaction.* One to three examples follow the charges, bond paths and interaction energies along a path, beginning with a proton transfer (malonaldehyde), and one compares the ground and an excited state of a small molecule.

*A moving observer.* $J^0$ is the density of a named observer. The basins and charges of HF (closed shell) and OH (open shell) are computed for observers that move at several speeds, along and across a bond, and the change is given as a function of $v/c$. The two are chosen because the electron current of a closed shell without a magnetic field is zero everywhere and that of a single open-shell state is not. OH is therefore taken in one state of its Kramers pair and not as the average of the two.

*Ascent and descent in more dimensions.* The two integrators, steepest ascent and the Biegler–König flow, are compared beyond three dimensions, to find what of each is general. (1) Model densities with exact populations in two to six dimensions, with error against cost for both methods. (2) The joint density of the electron and both nuclei of H₂⁺ and HD⁺, in its internal coordinates, with the mass-weighted gradient of the joint zero-flux condition: the regional populations of both methods must agree with each other and sum to one. (3) A driven density in $(t,x,y,z)$, from the time-dependent states that the spacetime critical-point search already reads. Here the metric decides the question. With a positive weight on the time axis, the paths climb to maxima in spacetime. With weight zero, each time has its own basins, which are followed from one time to the next. With the Lorentzian sign, a spacetime maximum does not attract the paths, so that basins of this kind are not defined by them. *Rule adopted:* each moment has its own atoms, the basins of the density on that time slice of the stated observer, and they are followed from one moment to the next. The change of the population of an atom is checked against the current through its moving walls. Where a maximum appears, vanishes or merges with another, the event is reported with its time, and no atom is carried through it by guess. A positive weight on time is computed for comparison only and labelled as such. The large explosion of H₄³⁺ stays a separate project.

*To be explored: the shape of the cells, from molecules to joint and spacetime dimensions.* This is a question, not a condition for the release; molecules in 1.3.0 use boxes. A box in $d$ dimensions has $2^d$ corners and a simplex $d+1$, and a box can be cut into simplices without new points. To be compared at equal error, by the number of evaluations of the density: boxes divided in all directions, boxes halved along one axis at a time, across the wall, and simplices, each with cells stretched by the curvature of the density, since a heavy particle has a narrower density than an electron. The first case is the joint density of H₂⁺ and HD⁺, where the regional populations must sum to one. In real time a cell is a spatial box at one moment, extended along time, and never joins the atoms of different moments. Where a mesh is out of reach, from about six dimensions, fixed evenly filling point sets with steepest ascent are compared with it; points are not drawn at random. The recursive division of cells by the owners of their corners is the idea of QTREE in critic2, which uses tetrahedra for the irreducible wedge of a crystal.

*Interatomic surfaces from the bond critical point.* The surface between two bonded atoms is traced from its bond critical point. The two eigenvectors of the Hessian with negative eigenvalues span the tangent plane there. Lines of steepest descent start on a small ring in that plane, spaced by the ratio of the two eigenvalues so that they do not bunch, and corrected for the curvature of the surface to second order. Downhill the lines are drawn to the surface, so that errors across it shrink. New lines are added where neighbours separate, and the trace ends at a density cutoff or where the surface ends at another critical point. Bond points that are degenerate or not converged are refused by name. *Checks:* the normal component of the gradient on the mesh; the walls that steepest ascent finds, point by point; and the planes that symmetry fixes. *Uses:* figures and the web tool, surface properties and the flow through a moving wall, and a side test near walls for steepest ascent. The existing fitted sheet in a ball stays. The work follows the change of the default integrator to steepest ascent and uses the same ODE solver.

*Where the energy sits.* The total interaction energy is fixed, and its division over space is a choice. The basin and pair energies are computed again with a second admissible energy density that has the same total, and the tables say which conclusions survive.

*Atoms of any shape in Lean.* The statements about which regions an action closes are extended from boxes to regions of any shape, atomic basins among them, by integrals over the volume, so that nothing is assumed about the smoothness of the surface. Point nuclei, and the converse for general regions, come after.

*A prediction that can fail.* A short list of predictions names, for each, the measured quantity, the rival theory and the result that would refute it. The numbers are written down before the comparison is made.

*Cost on ordinary molecules.* Formamide took more than 95 minutes where ethene took 10. The cause is found and the time brought down before more molecules are added, and the table of examples gives the time of every run.

Caffeine and aspirin are timed before they are promised. If AIM refuses the basin interaction energies of a molecule, its table gives the named reason.

The examples are installed with AIM, appear in the manual and on the site, and come first in the quick start. The Dirac–Maxwell theory keeps its own chapters.

*The molecules in the browser.* The analyzer page (`docs/playground.html`) gets a menu of these molecules, grouped by question, in place of its three buttons. Choosing one loads the RHF wavefunction that PySCF computed for the example and shows its stored AIM results at once, so the page and the manual give the same numbers; the analysis can also be run again in the browser. The page states the method, the basis set and the source of the geometry, and offers the wavefunction file for download. Typing a geometry stays possible for small molecules. That route uses the built-in code-test basis, and the page says that it is not for chemistry. A test checks that every entry of the menu loads and that its stored results agree with a new analysis.

*Two routes from PySCF.* The examples use an unmodified PySCF and its Molden files, so that nobody needs a modified program to try AIM. The PySCF branch with the AIM bridge, which runs AIM in memory and writes AIM-WFX and AIM-H5 files, is qualified on the same molecules and must give the same numbers.

*Any PySCF calculation, by a newcomer or an AI agent.* Somebody who has only the public repository must be able to take a finished PySCF calculation and get either a correct result or a clear reason why there is none.

- `AGENTS.md` opens with a section on using AIM, apart from the rules for developing it: how to install it, the commands, and a table of what each kind of calculation can give (RHF and UHF; Kohn–Sham; MP2, CCSD and CASSCF; effective core potentials; periodic and four-component states).
- A PySCF guide for users, and a short script that takes a finished calculation, exports the density that belongs to its method, records the method, and says what AIM can and cannot compute from it. The script works with an unmodified PySCF.
- Basin interaction energies of Kohn–Sham states from an unmodified PySCF. A Molden file does not name the functional, so AIM refuses them today. A functional that AIM does not support is refused by name.
- The manual takes a reader from nothing to a first analysis and says, for each program, where its developers publish it, its license, and the repository and branch that has AIM built in.
- Those branches must be right. On 26 December 2026 the `aim` branch of ChronusQ contained AIM 1.1.0, but those of PySCF, LSDalton, Dalton, DIRAC and MADNESS contained AIM 0.0.1, and the `aim-<host>` branches of the AIM repository, which `docs/qc-contributing.md` tells contributors to clone, were 983 commits behind 1.1.1. Each branch is brought up to the release and tested, or the documents stop sending readers to it.
- The check: an agent that has not seen the project gets the repository and a set of PySCF calculations, some of which AIM must refuse. What stops it is corrected, and the check is repeated before the release.

*MADNESS.* The first host whose density has no Gaussian basis. H₂ comes first, for the critical points, the bond path and the electron count, from the native multiwavelet density; it is run on the axes of the grid and also shifted off them, because on the grid its atoms are identical by construction. LiH follows: AIM populations beside the Mulliken, Löwdin and IAO populations that MADNESS computes from the same state. The native density is a polynomial in each box and its gradient jumps between boxes, so AIM needs a certificate over the polynomials of all the boxes that meet at a point before it accepts a critical point there. The Gaussian (WFX) route is qualified as well and labelled as a projected state; the interaction energies need the orbitals. Earlier native H₂ attempts did not resolve: a result that does not close is reported as open, with its reason.

*The LiH demonstration.* One example shows what a density without atomic orbitals gives to AIM. LiH is computed at one fixed geometry and with one method (Hartree–Fock), in MADNESS at two or more tightening precisions and with PySCF in Dyall v2z, v3z and v4z. One table and one figure give the charge of Li from each calculation: the AIM charge from the native multiwavelet density with its change between precisions, the AIM charges of the Dyall sets beside it, and the Mulliken, Löwdin and IAO charges of the same states. The MADNESS values of those three need a projection on atomic orbitals, so the projection basis and its spilling are stated with them. The question is whether the Dyall AIM charges approach the MADNESS value, and how far the other charges move with the basis; the answer is reported whichever way it comes out. The energies, the electron count and the position of the bond critical point are compared in the same table. It needs the certificate for the pointed maximum at a nucleus and the H₂ case first. It is written up in the manual with the inputs and the commands that reproduce it.

*Three carbon molecules without a basis set.* CH₄, CH₂F₂ and CF₄ are computed with Hartree–Fock in MADNESS at the geometries of the Dyall v2z calculations. The AIM charge of carbon and the electrostatic potential at its nucleus are compared with the Dyall v2z values, so that the part of each number that comes from the basis is known. The change between two MADNESS precisions is given beside each difference. The comparison starts only when the basins of H₂ and LiH are accepted on the native density, because carbon and fluorine have much sharper cores; if they do not resolve, that is reported as open, with its reason.

*LSDalton, Dalton and DIRAC.* These move here from 1.4.0. Each gets a complete build against the release, its AIM export tests, the acceptance case of the table above, and the comparison of its energy with AIM's for the same operator.

- LSDalton: also its molecular polarizability against the PySCF example, and one large molecule that shows the locality of the AIM analysis.
- Dalton: the in-process and exported RHF cases, and the induced current.
- DIRAC: also the update of `aim_4c_qualification`, which expects basin energies that AIM now refuses by name for the approximated integrals of DIRAC's default Hamiltonian.

*QCMaquis.* The strongly correlated case, where one Hartree–Fock determinant is a poor description. Its DMRG states supply the one- and two-particle density matrices that AIM needs for populations and interaction energies. Two cases: H₂ in CAS(2,2) against full configuration interaction in the same basis, where the energy, the density matrices and the AIM results must agree; then stretched N₂ in CAS(6,6) against the CASSCF of PySCF with the same orbitals. Its vibrational and pre-Born–Oppenheimer states are outside this release. It comes after the four programs above and does not hold the release.

*openLOWDIN.* The multicomponent host: quantum nuclei, positrons and muons beside the electrons. The order is H₂⁺ with quantum protons, where the energy, the species densities and the populations of $\Gamma_{MC}$ must agree with AIM's own calculation of the same state; clamped RHF water as the ordinary control; then one positronic molecule, HCOO⁻ with a positron, whose density is compared with the grid that openLOWDIN writes. Populations and critical points are the claim; the regional energies follow when the pair data can be read back. Correlated positronium hydride, muonic states and isotope series are later work. openLOWDIN is nonrelativistic: $\Gamma_{MC}^{rel}$ states come from DIRAC-NEO and from AIM. It does not hold the release.

*Nonrelativistic $\Gamma_{MC}$ and its species.* The openLOWDIN cases are also the reproduction of nonrelativistic $\Gamma_{MC}$ from an independent program, followed by one published result of Goli and Shahbazian in the same basis and geometry, if its inputs are given in full. Every table names the species beside the total field. The mass alone sets the weight, so an electron and a positron have the same weight, and $\Gamma_{MC}$ alone cannot tell which of them fills a basin: the population of each species, its charge and the net charge of the basin are reported together. The interaction energies of two or more identical quantum particles other than electrons (two positrons, for example) are partitioned from the pair density of that species; the test case is the openLOWDIN state `psh2_dimer_openlowdin.wfx`. A file without that pair density is still refused by the name `mc_bie_same_species_pair_absent`.

*What is covered in each program.* The manual and each program guide carry one table by type of calculation, not by test: for each type, whether the graph and populations and whether the interaction energies are available, and one of four words. *Tested*: a case passes with the named AIM version. *Earlier version*: a case passed with an older AIM and has not been repeated. *Refused*: AIM says no and names the reason. *Not tested*: nobody has shown it. The release needs one tested case for each type that it claims. The other cases, and all of them in the Zoo, are filled in after the release, and the table does not wait for them.

*One basis for every program.* Dyall v2z is the common basis of CONVENTIONS.md for matched comparisons. It covers H to Og, and because it is uncontracted the same functions serve a nonrelativistic and a four-component calculation. PySCF, DIRAC, Dalton and ChronusQ have it; for LSDalton it is written in that program's format and checked against the energy of PySCF. The crosswalk takes one molecule at one fixed geometry through each program, first at the nonrelativistic level, where the energies, critical points and populations must agree, and then in DIRAC with the Dirac–Coulomb Hamiltonian, where the difference is the effect of relativity. MADNESS, which has no basis, gives the limit that the basis is measured against. The 1.3.0 molecules use the Dyall sets only, and Dyall v3z and v4z are the check of the basis.

*Bond paths.* A picture shows a bond path dashed where the Laplacian of the density is positive at its bond critical point, and solid where it is negative, in the SVG, 3D PDF and browser views. The two bridges of diborane are the example.

*Atomic polarizabilities.* One worked example divides the static polarizability of an ordinary molecule into atomic contributions. The contributions must sum to AIM's molecular value, and that value must agree with finite-field calculations of the same state and basis in PySCF.

### 1.4.0: more host programs and the Zoo

- The Zoo: every type of calculation in the coverage tables of 1.3.0 gets its published case, with input, output and picture.
- The remaining host programs, each with a complete build, its export tests, its acceptance case and its coverage table.
- The general host on-ramp: the fchk reader, the SDK and the export guide.

### 1.5.0: H₂, AuH and Au₂ in an electromagnetic field

The molecules of 1.2.0 are placed in external electric and magnetic fields, and AIM reports how their critical points, basins, charge and current, and basin interaction energies (BIE) respond.

| Molecule | Nuclei | Field that defines the basins | Purpose |
|---|---|---|---|
| H₂ | clamped, and one or two quantum protons | $J^0$; $\Gamma_{MC}^{rel}$ with quantum protons | Reference case, small enough for independent checks |
| AuH | gold clamped; proton clamped and quantum | $J^0$; $\Gamma_{MC}^{rel}$ with the quantum proton | Main case: a heavy atom, a polar bond and a quantum proton together |
| Au₂ | clamped | $J^0$ | Heavy-element limit; quantum gold nuclei are not planned |

*First step: AuH with a quantum proton, without a field.* The four-component state with clamped gold and a quantum proton, and its AIM analysis in $\Gamma_{MC}^{rel}$, follow the H₂ states of 1.2.0 and are the reference for the state in a field. They need:

- the state itself, from the DIRAC-NEO driver with its integrals on several threads, after the threaded result is reconciled with the serial one for a heavy atom;
- a critical-point search box in `aim mc` that follows the most diffuse basis function, as in `aim run`: with the fixed box the nonrelativistic state is refused because its density is above the floor at the faces;
- the BIE of the nonrelativistic and four-component states, with closure against the analytic energy.

*Second step: the BIE of Au₂, without a field.* Release 1.2.0 has the energies, critical points and basin populations of clamped Au₂, but not its BIE. The four-component Dirac–Coulomb BIE is computed first, with closure against the energy of DIRAC, and is the reference for Au₂ in a field.

*Results reported for each basin*

| Perturbation | First order | Second order |
|---|---|---|
| Static electric field | induced density and dipole, polarizability with the motion of the basin boundary, BIE | outside this release |
| Static magnetic field | induced current, shielding, current-moment magnetizability; the BIE vanishes in every basin by time-reversal parity, which is tested | BIE as a symmetric tensor for each basin and basin pair; energy-curvature magnetizability, with the term that the current-moment value of 1.2.0 lacks |
| Frequency-dependent electric or magnetic field | induced density, current and BIE | outside this release |

Mixed electric–magnetic response is outside this release.

*Model.* The no-pair Dirac–Coulomb, Dirac–Coulomb–Gaunt or Dirac–Coulomb–Breit Hamiltonian, with the exact projector onto the positive-energy states of the one-electron Dirac operator in the field. Magnetic fields use London orbitals with restricted magnetic balance, so that the results do not depend on the gauge origin. The basins are those of the field-free selector, and their first-order motion is included.

*Routes to the perturbed states*

| States | Route | Status |
|---|---|---|
| H₂, clamped | Internal coupled-perturbed Kramers-restricted GASSCF: response of the orbitals, configurations and one- and two-particle densities | Designed, not implemented |
| AuH and Au₂, clamped | The internal engine stops at 32 spinors, and these molecules have 80 and 158 electrons. Planned: the perturbed states of DIRAC, from finite electric fields or from its linear response, read by AIM | Open: export and operator matching have to be designed |
| H₂ and AuH with quantum protons | Finite electric fields in DIRAC-NEO first; a magnetic field needs the coupled response of electrons and proton | Open: no design yet |

*Nonrelativistic comparison from LSDalton.* LSDalton computes the response to electric fields (static and frequency dependent) and to magnetic fields (shieldings, magnetic circular dichroism), but its AIM exporter writes only the unperturbed state. The export is extended to the perturbed density matrices and, for magnetic fields, to the derivatives of the London orbitals. AIM then partitions the response of ordinary molecules from an independent program. LSDalton is nonrelativistic, so this is the comparison for the series and not a source of its AuH or Au₂ results.

*Work, in order*

1. Independent references: a small Fock-space oracle, a Kramers-unrestricted brute-force solver, and one-electron finite-field states.
2. First-order response of the density and current, static and then dynamic, with its integrals.
3. Basin partition of the induced density and current, with the moving boundary.
4. First-order response of the two-particle density and of the BIE.
5. Second-order static magnetic response and its BIE.
6. Import of the perturbed AuH and Au₂ states, and the quantum-proton states in an electric field.
7. Export of the perturbed densities of LSDalton, first for the static electric field, where the polarizability example of 1.3.0 is the check, and then for the magnetic field.
8. The H₂, AuH and Au₂ series and its manual chapter.

*Acceptance*

- Basin responses sum to the molecular response, and the BIE response sums to the derivative of the molecular energy, without rescaling.
- Analytic response agrees with finite-field calculations that partition the field-dependent density again. This is the independent test of the boundary term.
- Results are independent of the gauge origin and of the thread count, and dynamic results reach the static ones at zero frequency.
- For large values of the speed of light the results reach the nonrelativistic magnetic response of 1.2.0.
- An unstable reference state, a degenerate state-specific magnetic response, or a system above an engine limit is refused by name.

*Decisions needed before the start:* the route for AuH and Au₂; the route for quantum protons; the treatment of the projector in a time-dependent field; which polarizability definition is the default; Gaussian or point nuclei for shieldings; and the size of the active space for which the BIE response is offered.

#### Separate project: the explosion of H₄³⁺ in Dirac–Maxwell form

Four protons that share one electron fly apart. This project computes that explosion with a Dirac electron, four quantum protons, their electromagnetic interaction and their motion in time. It is independent of the H₂, AuH and Au₂ series above, which does not wait for it.

*What exists in 1.2.0* (CONVENTIONS.md, Section 4.15): stationary states of one Dirac electron with four quantum protons on fixed sites, with the Coulomb, Gaunt and Breit interactions; the clamped Dirac electron in an electric field; and an experimental, nonrelativistic finite-element DVR for the size of the tetrahedron. The published animation of the explosion is nonrelativistic. A survey of package documentation (PyTDSCF, Quantics, Wavepacket, quantumGrid, PyQED, ATTOMESA; December 2026) found none that states all of these parts together.

*Work, in order*

1. *The electron at every size.* The Dirac state of the electron with clamped protons, from the compact tetrahedron to separated particles, for the ground state and the excited states that the motion couples to it, with the couplings between them. Check: large speed of light gives the nonrelativistic curves, and the separated limit is a Dirac hydrogen atom and three protons.
2. *The motion of the protons.* The DVR accepts these tabulated energies and couplings, and its boundary lets the protons leave. First the size of the tetrahedron alone, then the motions that break its symmetry. Check: an independent program for nuclear dynamics, PyTDSCF or Quantics, propagates the same curves from the same initial state.
3. *Density and current in time.* The four-currents of the electron and the protons at each time, with the continuity equation satisfied for each species, and from them the critical points and basins of $J^0$ in space and in spacetime. The critical points of $\Gamma_{MC}^{rel}$ follow once their spacetime report exists.
4. *The Maxwell field of the moving charges.* The retarded potentials and fields of these currents, with Gauss's law and the energy balance, including the radiated energy, as checks. The field is computed from the motion and does not yet act back on it.
5. *Action of the field on the particles,* and an applied field. Both need a magnetic field on the relativistic route, which 1.2.0 refuses. This step is research, and the project is complete and reportable without it.

*What to expect.* The relativistic change of the motion is very small for hydrogen. A scaled speed of light, labelled as a model device, makes it visible. The report has the four parts that every multicomponent result has, and says at each step which interactions are included: until step 5 it is a Dirac explosion with its Maxwell field, not a self-consistent Dirac–Maxwell one.

*Decisions needed before the start:* the initial state (which vibrational state, and how the electrons are removed); how many electronic states; and distinguishable protons, as now, or antisymmetrized ones.

## Three host integration deliverables

- **WFX export.** Support standard WFX interoperability with AIM and other AIM/QTAIM programs and document the optional [AIM-WFX-3.0](CONVENTIONS.md) extensions. Verify the representable native state and the exported density independently of any libaim integration.
- **Standalone and archival (`aim_h5`-first).** Write [`aim_h5 v1.0`](CONVENTIONS.md#48-aim-hdf5-format-aim_h5-v10-default-h5-aim_h5-permitted) (`.aimh5`) as the efficient binary project container, with WFX as a text companion on its representable domain. Preserve the solver input, native checkpoint, state identity, unfurled basis, `/integrals`, exported field, and `/aim` topology/basins/BIE results. Use a distinct `.aimh5` path and retain the native checkpoint.
  For real-space and plane-wave solvers, preserve the native numerical field with its mesh, units and boundary
  conditions. Report any Gaussian WFX conversion separately with measured representation errors.
- **In-process integration and host documentation.** Link the solver to the [C17 ABI](include/AIM.h) through shared or static libaim, or build the
  generated C17 hosted copy in the host. Gaussian and spinor adapters can pass supported native data directly to
  `aim_wfn_create_gto` or `aim_wfn_create_raw_prims` and run the C analysis without file or Python I/O.
  `aim_wfn_write_wfx3` can serialize a compatible handle. A native numerical density can supply the
  `aim_density_source` callback for molecular critical-point search. Qualify periodic grids, basin integration
  and spacetime observables against their own boundary and field requirements.

Review, qualify and document each deliverable separately in the relevant host repository under its terms. Preserve the host's own build and physics defaults, upstream license and notices. Publish installation, options, examples and supported methods in the host's documentation. Coordinate the revisions and acceptance evidence with AIM according to [HOST_SYNC_SPEC.md](HOST_SYNC_SPEC.md#independent-host-deliverables).

## State verification

1. Record the solver revision, Hamiltonian, method, geometry, basis and core model. Identify the actual solver
   state, including the root, symmetry, or declared ensemble and weights. Label transition and response densities
   by their endpoints or perturbations. For a dissociation series, track roots between geometries by overlap.
2. Preserve the native 1-RDM, natural orbitals and occupations, or native field and the data needed to reconstruct
   it. Check particle counts and trace in the appropriate metric. For spinor or multicomponent observables, check
   the component or species contributions and conventions individually.
3. Compare native and AIM density values at independent probes. Check derivatives and currents when the intended
   observable requires them. Where both integrations exist, use the same solver state to check the WFX and direct
   C routes against each other and against the native probes.
4. Bind the checkpoint, field, state identity, AIM library, and checks by digest. Store the raw topology, basin
   convergence, population residual and other computed observables inside `/aim` of the `.aimh5` container (or as an external `aim.result.v1` JSON + HDF5 pair).

For the sequential all-electron neutral-atom comparison campaign (H–Og), apply the [common basis policy](CONVENTIONS.md#41-preferred-real-spherical-harmonics-vs-unreduced-cartesian-shells). Use a common Dyall v2z first rung for the nonrelativistic and relativistic Gaussian controls in AIM, DIRAC and PySCF, with matched Hamiltonian and nuclear/state specifications for cross-host comparisons. Compare those against the independently converged native radial or multiwavelet representations. Keep larger and diffuse basis rungs available for spectroscopy and molecular response where the target observable requires refinement. Refine with cc-pVXZ nonrelativistic controls on appropriate light elements and Dyall v3z/v4z relativistic controls. Record the actual basis data digest, angular convention and any active/core projection. The host's existing native test inventory retains its original basis and model.

These are qualification targets. Each solver and state class earns coverage when its native-state and AIM evidence
passes these checks.

The state checks of `libaim` take arrays (`aim_state_check_*` in `src/aim_state_check.c`), so host bridges and standalone C17 tools call the same pure-C17 verification routines directly on native checkpoint arrays and WFX/HDF5 exports, emitting machine-readable verification receipts with file SHA-256 digests and library version metadata without Python or Wolfram runtime dependencies.

<a id="internal-molecular-ion-benchmark"></a>

## Internal H₂⁺ and HD⁺ precision benchmark

AIM's in-house benchmark on `aim-pachucki-komasa` uses the one electron and both finite-mass nuclei of H₂⁺ and HD⁺ to demonstrate bonding and its term-by-term closure. Start with the nonrelativistic three-body Coulomb eigenstates for the lowest two vibrational levels at total orbital angular momentum zero. Reproduce independent whole-system energies and the spin-averaged fundamental transition before evaluating smaller effects. Use H₂⁺ to check symmetry and HD⁺ to expose finite-mass asymmetry. Retain the clamped-nucleus comparator, the instantaneous spatial selector, and the joint partition with its own normalization. A stationary spacetime ridge and a driven event require separate evidence.

| Calculation | What the benchmark must close |
| --- | --- |
| Finite-mass Coulomb baseline | Independently evaluate each kinetic, electron–nuclear, and nuclear-pair term. Sum regional and pair terms back to those totals, including boundary terms from the chosen kinetic form. Record the virial residual and the joint averages of separation and inverse separation. |
| Leading relativistic, recoil and finite nuclear size | Match the reference Hamiltonian and masses. Evaluate the complete operator groups at the declared order and verify the local coalescence and momentum terms with the joint state. Use a separate matching calculation for terms already included in a four-component baseline to avoid double counting. |
| Radiative and higher-order terms | Calculate the finite-mass Bethe logarithm and regularized recoil terms. Resolve the current-response contributions into basin pairs while keeping the molecular propagator, including its continuum. Require regulator and matching-scale cancellation at the level of the complete operator group. Extend order by order to published one- and two-loop corrections and separate spin-dependent couplings where required by the observable. |

For every completed operator group, record the basis and quadrature convergence, the raw residual between the regional sum and the independent AIM total, the difference from the published operator value, and the uncertainty of the transition. A high-precision pass applies to an explicit Hamiltonian and truncation order. The existing fixed-nucleus tabulated radiative contact term is a control for the electronic limit. It does not provide the finite-mass response required by this benchmark.

Pachucki and Komasa develop the high-precision strategy for neutral molecular hydrogen. The ion targets use the published three-body results of Korobov, Hilico, and Karr. [Neutral H₂ methodology](https://pubs.acs.org/jctcce/article/21/24/12664/3693725/From-First-Principles-to-Quantum-Electrodynamics) · [Ion benchmark](https://doi.org/10.1103/PhysRevLett.118.233001) · [Updated spin-averaged ion transitions](https://doi.org/10.1103/PhysRevA.104.032806) · [Finite-mass Bethe logarithms](https://doi.org/10.1103/PhysRevA.86.044501)

## From molecular density to the chemical action

Use the fixed-nucleus Born–Oppenheimer problem as a reference. Track the electronic state and correlation model,
the treatment of each nucleus, relativistic terms, and time evolution independently. Then record which observables
the supplied data determine. A matched 1-RDM supports one-particle properties. Pair observables require the
appropriate pair density. A moving-basin balance also needs currents, the motion of the interatomic surface,
and any caps and sources used in the balance.

H₂⁺ → HD⁺ is the first comparison. Use the H₂⁺ symmetry plane as a control for the quantum-nuclear stress and
test the change on the HD⁺ interatomic surface with different nuclear masses. Keep the fixed-nucleus reference,
finite-mass model and field conventions explicit. Reuse the same checks as the work advances toward
\(\mathcal L_{\rm chem}\) and \(\mathcal G_{\rm chem}\), where the action and geometric representation need
evidence for the additional particle and field sectors. See the [internal molecular-ion benchmark](#internal-molecular-ion-benchmark).

For molecular dynamics, save positions, Cartesian velocities, the masses used in the run, and derived mechanical
momenta for each atom or ion. Match those arrays to the electronic field and AIM result at the same step and
time. Record the propagation method and the active electronic state or ensemble. Keep the electronic current
and the normal velocity of the interatomic surface as separate fields when evaluating a moving balance.

CP2K can print co-sampled [positions](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/PRINT/TRAJECTORY.html)
and [velocities](https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/PRINT/VELOCITIES.html) using the same MD cadence.
Under `MOTION / PRINT`, enable both print sections, use `FORMAT XYZ`, and give both the same `EACH / MD`
interval. Record step, time, atom order, velocities, mechanical momenta, and the corresponding AIM frame container in HDF5/WFX/JSON so trajectory integration and moving-surface balances track the time-resolved electron density cleanly.

## Classic Bader, Laidig, Keith, & Oviedo Benchmark Corpus — Done Right

Re-establish the classic QTAIM benchmark molecules and ions on exact physical foundations, comparing canonical `aim` observables side-by-side against quarantined legacy formulations (`--legacy bader-virial,oviedo-iqa,keith-response`):

| Class | Benchmark Molecules & Ions | Canonical `aim` Observable Focus |
| --- | --- | --- |
| Closed-shell diatomics & hydrides | `H2`, `N2`, `CO`, `HF`, `HCl`, `LiH`, `BeH2`, `BH3`, `CH4`, `NH3`, `H2O` | Punctured-Maxwell `BIE`, Zero-ODE 2D IAS flux, exact $N(\Omega_A)$ & $L(\Omega_A)$ |
| Cumulenes, carbonyls, & multiple bonds | `CO2`, `CS2`, `OCS`, `N2O`, `HCN`, `HNC`, `C2H2`, `C2H4`, `C2H6`, `H2CO` | Bond-path ellipticity, ring/cage topology, polarizability & bond-dipole partition |
| Homologous `CH2` transferability series | `CH4`, `C2H6`, `C3H8`, `n-C4H10`, `C6H6` | Group additivity of $N(\mathrm{CH}_2)$, $G(\mathrm{CH}_2)$, $E_{\mathrm{BIE}}(\mathrm{CH}_2)$, & $\alpha_{ij}(\mathrm{CH}_2)$ |
| Non-nuclear attractors & ionic/charge-shift classics | `Li2`, `Na2`, `LiF`, `NaCl`, `F2` | Separate NNA basin integration (no forced nuclear assignment) & local Maxwell binding |
| Charged ions (origin-dependence testbed) | `NH4+`, `H3O+`, `CN-`; `OH-` and `HCO+` are expected refusals (`AIM_ERR_PRECISION`) in the compact built-in basis, whose RHF ground state breaks the cylindrical symmetry (OH- with diffuse functions is planned for a later release) | Origin-invariant moving-IAS response vs origin-dependent Keith $\boldsymbol{\mu}_{\mathrm{CT}}$ |

- **Canonical Response & Energy Protocol:** Compute electric-field atomic polarizabilities $\alpha_{ij}(\Omega_A) = \partial\mu_i(\Omega_A)/\partial\mathcal{E}_j$ via exact Leibniz–Reynolds differentiation of the moving zero-flux basin $\Omega_A(\mathcal{E})$ — combining the bulk intra-basin polarization term $-\int_{\Omega_A}(\mathbf{r}-\mathbf{R}_A)(\partial\rho/\partial\mathcal{E}_j)\,dV$, the exact 2D IAS moving-boundary surface term $-\oint_{\partial\Omega_A}(\mathbf{r}-\mathbf{R}_A)\rho(\partial\mathbf{x}_{\mathrm{IAS}}/\partial\mathcal{E}_j\cdot\mathbf{n}_A)\,dS$, and physical 2D IAS charge-flux / conformal Witt bivector pairing (without arbitrary bond-tree heuristics) — together with local 3D Punctured-Maxwell `BIE` curvature $\partial^2 E_{\mathrm{BIE}}(\Omega_A)/\partial\mathcal{E}_i\partial\mathcal{E}_j$. Compare against quarantined `--legacy keith-response,bader-virial,oviedo-iqa` (`examples/example_keith_bader_revisited.c`).

## Basin-resolved nuclear-spin couplings and AB/ABX spectra — research target

Do not conflate the two spectroscopic uses of “hyperfine.” In EPR, the electron–nuclear hyperfine tensor $\mathbf A_N$ couples electron spin to nucleus $N$. In ordinary NMR, the AB and ABX labels describe nuclear spin systems: AB denotes two strongly coupled, magnetically inequivalent nuclei; ABX adds a third nucleus whose resonance is well separated from that AB pair. The NMR multiplet pattern follows from the full nuclear-spin Hamiltonian, including the chemical-shift separations and $J_{AB}$, $J_{AX}$, and $J_{BX}$; an AIM basin population alone cannot classify it. [Pople spin-system notation](https://www-keeler.ch.cam.ac.uk/Irvine/chapter2.pdf#page=16)

`aim_eval_magnetic_response` already reports a target-nucleus-by-source-basin matrix for induced-current NMR shielding, but this is a shielding decomposition, not an indirect spin–spin coupling or EPR hyperfine decomposition. Extend the response machinery only after the total observable is established independently:

1. For EPR, calculate the total $\mathbf A_N$ with its Fermi-contact, spin-dipolar, and orbital/spin–orbit terms. Partition the underlying electronic spin response by source basin and target nucleus, retain any moving-boundary/flux terms required by the chosen observable, and demonstrate exact recombination to the molecular tensor.
2. For NMR, calculate the total indirect $J_{AB}$ tensor from a mixed nuclear-spin response (or equivalent mixed energy derivative), then define gauge-invariant source-basin contributions whose sum closes to the full coupling. Keep the orbital and Fermi-contact/spin-dipolar channels distinct and report basis, response, and relativistic conventions.
3. On an AB and an ABX benchmark, combine the independently verified shifts and pairwise $J$ constants in the exact nuclear-spin Hamiltonian. Compare transition frequencies and intensities with the measured spectrum while tracking how the simulated pattern changes with field as $\Delta\nu/J$ changes. Report the basin contribution matrix as an explanation of coupling provenance, not as a replacement for the spin-Hamiltonian calculation.

The current code has atom/basin current contributions for shielding and selected H₂⁺/HD⁺ hyperfine observables, but no general molecular EPR $\mathbf A_N$ or NMR $J_{AB}$ basin decomposition. This item remains exploratory until the response operators, boundary terms, and closure identities are derived and verified.
