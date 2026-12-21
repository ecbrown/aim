# Quantum chemistry integrations for AIM

Develop each integration on the maintainer's `aim` branch, with the official solver repository as `origin`.
Keep the official Git history so later upstream changes can be merged and checked against the same native-state controls.

AIM 0.0.1 is a standalone release. AIM 0.0.2 is the core release of the library and CLI: every external QC bridge ships with it as a preview. Additional programs follow as their acceptance cases pass. Apply the [native-state and observable acceptance criteria](HOST_SYNC_SPEC.md) to each case. AIM 0.0.4 prioritizes the independently verified native electronic-structure, atomic spectra and response, full symmetry and regional field methods. Representative matched external calculations remain independent scientific controls. The 0.0.5 host qualification and release integration track comprises ChronusQ, LSDalton, MADNESS, Dalton, standard DIRAC, openLOWDIN, PySCF, BAGEL and GRASP. Continue the existing campaign in bounded resumable batches, and prepare the independently reviewable host exports and source branches while the core is qualified. Bind each complete integration acceptance to the exact signed core and host revisions.

The openLOWDIN precursor at signed host revision `571fca18eba088180cc0a20be38450e96602d997`, built with AIM `bee8e0c5dad28ef71b6c987b3057a0017b4cd357`, passed its clamped RHF water and H₂⁺ NEO-HF reference cases and emitted both WFX and AIM-H5 archives. The matched AIM lab-frame product-state calculation with cc-pVDZ/prot-sp-iso, proton masses 1836.1526734300 and centers at ±1 bohr gave −0.51281325011451651 hartree, within `6.52e-12` hartree of the native H₂⁺ energy. This is a finite-basis product-state energy control. For water, independent WFX and AIM-H5 BIE-off readbacks certified C2v and agreed per basin to roundoff. The raw population deficit `2.27382e-4` meets the audit tolerance `0.005`, with the run parameter `1e-4` recorded separately. Pair-data usability after readback and regional energy closure remain open. The joint-manifold, conditional, spacetime and correlated-energy controls remain separate requirements for multicomponent qualification. The next openLOWDIN discriminators are independent native species density and analytic-jet comparisons for H₂⁺, a positron density-grid comparison (`HCOOPs.HF.densOrbCube`), and correlated positronium hydride (`PsH.FCI-DZ`) within the available rank coverage. Follow with positive and negative muon states, isotopic nuclear mass controls (`CHDTHemu.massTest`), and explicitly modeled neutral-helium and quantum-oscillator cases. Preserve stable species and exchange identities, finite masses, signed charges, quantum/classical roles, spin/statistics, number and pair contractions, and interaction kernels. Use the same species-indexed number-density machinery for each particle, retain the mass-weighted nonrelativistic MC-QTAIM selector, and verify mixed-species operators independently. Annihilation, decay, functional and external-potential terms require distinct model evidence. Inspect actual exported rank coverage for every case before claiming joint or regional pair observables.

The ChronusQ scalar RI/Cholesky controls at `f12e83eca3b100cf82dbe110be1e5472d87497e7` passed the selected native tests and wrote state exports. The exporter withholds the native energy-term decomposition for the approximate two-electron operator. The file-level approximation record and independent state/operator verification are still required before energy qualification.

GRASP joins v0.0.5 specifically for a representative DIRAC–GRASP atomic spectrum comparison and AIM analysis of the corresponding states. The first controls use hydrogen and helium, where independent exact references are available. Qualify the native large and small radial spinor components, quadrature and normalization, state and angular-momentum identity, nuclear model, configuration mixing and operator coverage. Its numerical radial-spinor MCDHF and relativistic CI results provide an independent reference alongside the matched Dyall Gaussian calculations in AIM, DIRAC and PySCF. Record the sequential H–Og campaign plan with controlled valence correlation for further execution. Exhaustive neutral-atom calculations and comprehensive high-Z spectra belong to the later campaign. Native radial density and pair information need a corresponding numerical AIM representation. MADNESS joins the atomic reference campaign as the third independent representation, with adaptive multiwavelets for matched one-electron or mean-field H and He controls where the native relativistic or nonrelativistic operator and field support are verified. Any Gaussian export requires separate fit verification. First qualify each program's native states and data paths independently against appropriate analytic or numerical references. Then perform the matched-code comparison and AIM analysis of the independently verified states. See the [GRASP integration note](docs/notes/programs/grasp.md).

The proposed v0.0.6 host focus is CP2K, Quantum ESPRESSO and Elk. Establish the shared periodic density and cell conventions, native mesh and reciprocal-space metadata, and raw zero-flux basin closure. Use the matched periodic and molecular controls listed below to distinguish all-electron, pseudopotential and GAPW representations. Preserve native WFX interoperability where the representation supports it, and use AIM-H5 or the native density interface for representation-specific periodic data. Advance each host's exact export, independent readback and in-process pathways separately. The v0.0.5 molecular and relativistic host qualification remains the current release campaign. The [remaining QC inventory](REMAINING_QC.md) ranks the other registered hosts by additional scientific coverage and includes a first discriminating qualification for each. Its assignments are provisional until the additional v0.0.6 hosts have been recorded.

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

For the sequential all-electron neutral-atom comparison campaign (H–Og), apply the [common basis policy](CONVENTIONS.md#41-preferred-real-spherical-harmonics-vs-unreduced-cartesian-shells). Use the same Dyall v2z radial primitives for nonrelativistic and relativistic controls, with matched Hamiltonian and nuclear/state specifications for cross-host comparisons. Refine with cc-pVXZ nonrelativistic controls on appropriate light elements and Dyall v3z/v4z relativistic controls. Record the actual basis data digest, angular convention and any active/core projection. The host's existing native test inventory retains its original basis and model.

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
