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
  generated C17 amalgamation in the host. Gaussian and spinor adapters can pass supported native data directly to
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

The state checks of libaim take arrays, so a verifier for a program reads that program's files and calls the same
checks. For DIRAC the verifiers are Wolfram Language scripts in `wolfram/verifiers`, on the readers in
`wolfram/AIMDirac.wl`. Each one reads a checkpoint and the exported WFX, rebuilds the native matrix in the WFX
spinor order, runs libaim's check and its native Wolfram version, and writes a receipt: the clauses by name with
their status, the verdict, the SHA-256 of both files, and the version and SHA-256 of libaim. The receipt also gives
the verdict under the rule of the earlier Python tools. A clause for a record that an older or newer file does not carry
in the form that those tools read is marked as not recorded or limited; when the matrices agree and every other clause
holds, the verdict is PASS-LIMITED, which is not PASS: a script exits with status 0 for PASS only. Only six named
clauses about the provenance and labeling of the files can be limited; the clauses that compare the matrices never are.
A native SCF reference has its own script, `wolfram/verifiers/VerifyDiracSCFReference.wls` (package
`wolfram/AIMDiracSCF.wl`): it unfolds the checkpoint's contracted basis onto the primitives of the WFX, runs
`aim_state_check_scf` and its Wolfram version at fixed probe points, types the reference as Hartree-Fock-type or Kohn-Sham
PBE, and writes the receipt of the earlier Python tool.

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
interval. These files record the completed step, including the final velocity update. Use the same label mode
for both streams and the mass source. Quickstep's output mass table uses element labels. For a FIST run with
custom kinds, enable `PRINT_ATOM_KIND T` to retain the names used in its table.

```sh
python tools/cp2k_xyz_trajectory.py run-pos-1.xyz run-vel-1.xyz motion.json \
  --cp2k-input run.inp --mass-map masses.json --hdf5 motion.h5
python tools/aim_result_io.py validate motion.json
```

The [trajectory packer](tools/cp2k_xyz_trajectory.py) accepts an atom-ordered mass map checked against explicit
`&KIND MASS` values. For masses resolved by CP2K, use `--cp2k-output run.out` in place of the input and map.
The output table reports masses to four decimal places in unified atomic mass units. The packer checks step,
time and atom order before calculating mechanical momentum. Use
`--aim-result STEP=PATH` to associate an AIM result with a frame and preserve its digest. Keep the input,
matching electronic checkpoint and result together for independent state and geometry validation.

To estimate a trajectory average of a basin observable, track that basin, compute the observable for each
frame, then average the resulting time series. An AIM calculation on the averaged density has its own basin
boundaries and its own observables.
