# Quantum chemistry integrations for AIM

Develop each integration on the maintainer's `aim` branch, with the official solver repository as `origin`.
Keep the official Git history so later upstream changes can be merged and checked against the same native-state controls.

| Solver | First qualification | Export and state evidence |
| --- | --- | --- |
| [NWChem](https://github.com/nwchemgit/nwchem) | All-electron water SCF, followed by a separate ECP case. | Start with [AIMFILE](https://github.com/nwchemgit/nwchem/wiki/Properties). Check WFX against the matching native density and record whether an ECP export includes electron-density functions for its removed core. |
| [Octopus](https://gitlab.com/octopus-code/octopus) | One field-driven molecule with a moving interatomic surface. | Save time-resolved native density and current, the initial state and driving field, the grid and boundaries, and the current convention. Archive the moving surface, cap terms, fluxes and sources with the integrated balance. |
| [ChronusQ](https://github.com/xsligroup/chronusq_public) | Compare a matched four-component molecular state with DIRAC. | Export the native spinor 1-RDM or equivalent natural spinors. Check component order, large and small components, normalized trace, picture change where applicable, and pointwise \(J_e^0\). |
| [CNEO PySCF](https://github.com/theorychemyang/pyscf) | A shared-proton control with independently checked electronic and proton densities. | Export a WFX for the electronic sector and bind it to the native, separately normalized nuclear density matrices and their bases. Preserve species and isotope labels, masses, and the precise weighting used to construct the AIM field. |
| [Quantum ESPRESSO](https://gitlab.com/QEF/q-e) | fcc Au compared with an all-electron Elk calculation at matched lattice and functional settings. | Preserve the native plane-wave or reconstructed PAW density with the cell, k-point weights, occupations, cutoffs, density convention and core treatment. Report grid refinement and each field's normalization. |
| [Psi4](https://github.com/psi4/psi4) | Start with an H₂ FCI root in a small basis, then qualify a coupled-cluster density. | Export WFX from the chosen native 1-RDM or its natural orbitals and occupations. Preserve its relaxation convention, orbital ordering and metric. Check it against the solver's pointwise density. |

## Two ways to run AIM

- **Standalone and archival (`aim_h5`-first).** Write [`aim_h5 v1.0`](CONVENTIONS.md#48-aim-hdf5-format-aim_h5-v10-default-h5-aim_h5-permitted) (`.aimh5`) as the primary single-file binary project container alongside [AIM-WFX-3.0](CONVENTIONS.md) (`.wfx`) as its lossless text companion / non-HDF5 fallback. Store the solver input, native checkpoint, state identity, unfurled basis, `/integrals`, exported field, and `/aim` topology/basins/IQA results together.
  For real-space and plane-wave solvers, preserve the native numerical field with its mesh, units and boundary
  conditions. Report any Gaussian WFX conversion separately with measured representation errors.
- **In process.** Link the solver to the [C17 ABI](include/AIM.h) through shared or static libaim, or build the
  generated C17 hosted copy in the host. Gaussian and spinor adapters can pass supported native data directly to
  `aim_wfn_create_gto` or `aim_wfn_create_raw_prims` and run the C analysis without file or Python I/O.
  `aim_wfn_write_wfx3` can serialize a compatible handle. A native numerical density can supply the
  `aim_density_source` callback for molecular critical-point search. Qualify periodic grids, basin integration
  and spacetime observables against their own boundary and field requirements.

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

These are qualification targets. Each solver and state class earns coverage when its native-state and AIM evidence
passes these checks.

The state checks of `libaim` take arrays (`aim_state_check_*` in `src/aim_state_check.c`), so host bridges and standalone C17 tools call the same pure-C17 verification routines directly on native checkpoint arrays and WFX/HDF5 exports, emitting machine-readable verification receipts with file SHA-256 digests and library version metadata without Python or Wolfram runtime dependencies.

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
evidence for the additional particle and field sectors. See the [flagship baseline](FLAGSHIP_CUT.md) and
[follow-up](FLAGSHIP_FOLLOWUP.md).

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
| Closed-shell diatomics & hydrides | `H2`, `N2`, `CO`, `HF`, `HCl`, `LiH`, `BeH2`, `BH3`, `CH4`, `NH3`, `H2O` | Punctured-Maxwell `IQA`, Zero-ODE 2D IAS flux, exact $N(\Omega_A)$ & $L(\Omega_A)$ |
| Cumulenes, carbonyls, & multiple bonds | `CO2`, `CS2`, `OCS`, `N2O`, `HCN`, `HNC`, `C2H2`, `C2H4`, `C2H6`, `H2CO` | Bond-path ellipticity, ring/cage topology, polarizability & bond-dipole partition |
| Homologous `CH2` transferability series | `CH4`, `C2H6`, `C3H8`, `n-C4H10`, `C6H6` | Group additivity of $N(\mathrm{CH}_2)$, $G(\mathrm{CH}_2)$, $E_{\mathrm{IQA}}(\mathrm{CH}_2)$, & $\alpha_{ij}(\mathrm{CH}_2)$ |
| Non-nuclear attractors & ionic/charge-shift classics | `Li2`, `Na2`, `LiF`, `NaCl`, `F2` | Separate NNA basin integration (no forced nuclear assignment) & local Maxwell binding |
| Charged ions (origin-dependence testbed) | `OH-`, `NH4+`, `H3O+`, `CN-`, `HCO+` | Origin-invariant moving-IAS response vs origin-dependent Keith $\boldsymbol{\mu}_{\mathrm{CT}}$ |

- **Canonical Response & Energy Protocol:** Compute electric-field atomic polarizabilities $\alpha_{ij}(\Omega_A) = \partial\mu_i(\Omega_A)/\partial\mathcal{E}_j$ via exact Leibniz–Reynolds differentiation of the moving zero-flux basin $\Omega_A(\mathcal{E})$ — combining the bulk intra-basin polarization term $-\int_{\Omega_A}(\mathbf{r}-\mathbf{R}_A)(\partial\rho/\partial\mathcal{E}_j)\,dV$, the exact 2D IAS moving-boundary surface term $-\oint_{\partial\Omega_A}(\mathbf{r}-\mathbf{R}_A)\rho(\partial\mathbf{x}_{\mathrm{IAS}}/\partial\mathcal{E}_j\cdot\mathbf{n}_A)\,dS$, and physical 2D IAS charge-flux / conformal Witt bivector pairing (without arbitrary bond-tree heuristics) — together with local 3D Punctured-Maxwell `IQA` curvature $\partial^2 E_{\mathrm{IQA}}(\Omega_A)/\partial\mathcal{E}_i\partial\mathcal{E}_j$. Compare against quarantined `--legacy keith-response,bader-virial,oviedo-iqa` (`examples/example_bader_keith_revisited.c`).
