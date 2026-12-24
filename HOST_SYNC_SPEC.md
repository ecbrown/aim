# Quantum chemistry programs and AIM

Each bridge targets WFX export for representable states, AIM-H5 export where the host supports HDF5, and hosted C17 analysis of native data. Planned solver feedback lets a host use an AIM result in a later calculation step. For active-space proposals, the host supplies candidate orbitals, state and symmetry constraints, and the basins of interest. AIM supplies the regional overlap information. The host chooses a valid GASSCF occupation model, including the CASSCF case, and owns the next electronic-structure calculation. Verify and report these capabilities separately for each host and method.

AIM 0.0.1 is a standalone release. AIM 0.0.2 is the core release of the library and CLI: every external QC bridge ships with it as a preview. AIM 0.0.4 prioritizes qualified native methods and representative matched external controls. AIM 1.0.0 provides the standalone library and CLI. The first complete host qualification target is ChronusQ in 1.1.0; LSDalton, MADNESS, Dalton, standard DIRAC, openLOWDIN, PySCF, BAGEL and GRASP follow in subsequent releases. Run the complete configured native inventories in bounded resumable batches, recording every case and any justified skip or refusal. Verify each eligible state and deliverable independently, with native execution, export, AIM analysis, closure and Zoo publication status recorded separately. Host-specific source branches can be cut from reviewed signed host commits while the core release is being completed. At integration signoff, use the exact host commit named by its passing end-to-end acceptance receipt for the signed annotated tag, paired with the exact qualified core bundle. Verify the authorized Gitea release and any separately authorized public mirrors, subject to the host's distribution terms. For integration development, use host-specific AIM branches including `aim-dirac`, `aim-chronusq`, `aim-madness`, `aim-dalton`, `aim-qcmaquis`, `aim-elemco`, `aim-lsdalton`, `aim-elk`, `aim-quantum-espresso`, and `aim-cp2k` for the full suite campaigns. Merge verified AIM changes into `master` and continue the host forks' development on `aim`.

The [contributor workflow](docs/qc-contributing.md) gives each documented host a clean-checkout command. It records separate native and AIM results and accepts pull requests on the relevant AIM or host integration branch.

## Independent host deliverables

Coordinate changes in AIM and the QC program through three separately reviewable and testable deliverables. Retain each project's repository, upstream history, license, copyright notices and source-distribution obligations.

1. **WFX interoperability.** Add or improve the host's WFX writer for AIM and other AIM/QTAIM analysis programs. Qualify standard WFX fields with independent readers where available and document separately versioned AIM extensions. Validate the selected native state, reconstructed density, units and basis conventions. The writer must be usable with the host independently of the AIM library.
2. **AIM-H5 handoff.** Export an efficient versioned `.aimh5` container with the native representation, state and operator identity, basis, orbitals, required RDMs, units and available integrals or other operator data. Preserve the native host checkpoint and verify matching state data and numerical readback. Record unsupported fields and observables explicitly. The binary handoff is independently usable by standalone AIM.
3. **Native host integration and documentation.** Provide an optional in-process bridge where the host can support it, using the C ABI or appropriately licensed hosted bundle. Qualify the integrated path against native state data and the file-based routes where they are available. Update the QC program's own build, input, output, examples and method-limit documentation, including its WFX and AIM-H5 export options.

Maintain separate commits or reviewable patch series, tests and acceptance receipts for these deliverables, with exact host and AIM revisions. A host's WFX exporter and binary handoff may be released independently of the in-process integration. Keep AIM core changes in the AIM repository and host-specific changes in the host repository under its applicable terms. When carrying MIT-licensed AIM code into a host, retain AIM's license and copyright notice alongside the host's existing notices. Check the terms for the exact mixed distribution and any redistributed dependencies or assets before mirroring or packaging it. Restricted host materials remain local unless their terms permit the destination.

Credit the original program and its scientific methods in the host documentation, AIM manual and relevant benchmark records, using the program's recommended citations and the original method and basis references. Preserve upstream authorship in source history and acknowledge independently obtained reference data. Design exporter and analysis contributions so upstream maintainers and users of other analysis programs can benefit from the independently useful functionality. Offer reviewable host-specific contributions through the upstream project's normal contribution process when authorized.

## Features and data handoffs, 2026-12-10

| Program | Electronic-structure role | What it supplies to AIM | Verified scope and open work |
| --- | --- | --- | --- |
| DIRAC | Molecular four-component relativistic and X2C calculations, with correlated methods including CI and coupled cluster | Spinor checkpoints and WFX for mapping the electron density $J_e^0$. Selected correlated states need their native spinor 1-RDM or natural spinors. The SCF's two-electron operator (integral classes, `LVCORR` model and its small-component charges) and a complete energy-term manifest travel with every export (CONVENTIONS.md 4.4), so AIM partitions the operator DIRAC solved and checks each term against DIRAC's own. | SCF and selected correlated-root WFX-to-AIM HDF5 are verified. Export and analysis coverage vary by method and state. [DIRAC program paper](https://arxiv.org/abs/2002.06121) |
| BAGEL | Four-component Dirac–Hartree–Fock and relativistic multireference wavefunctions, including CASSCF with Gaunt or Breit terms | Large and small spinor components and selected active-space RDMs from the `aim` branch | For later qualification, use a correlated four-component root by matching the native and exported state, verifying the active/inactive pair reconstruction, and checking molecular and regional AIM expectations against the native operator. [BAGEL reference](https://doi.org/10.1002/wcms.1331) · [Four-component CASSCF](https://doi.org/10.1063/1.5036594) |
| PyBERTHA | Four-component Dirac–Kohn–Sham and real-time propagation | Large and small spinor components, density matrices, and time-resolved export on supported paths | For later qualification, compare native and reconstructed density and current in a named frame. Qualify matching molecular and regional observables separately. A moving worldtube requires boundary geometry and time dependence. A Kohn–Sham export does not supply a correlated physical pair density. [PyBERTHART](https://doi.org/10.1021/acs.jctc.0c00053) |
| OpenMolcas | CAS/RAS/GAS multiconfigurational orbitals, CASPT2 and RASSI state interaction including spin–orbit coupling | Restricted SCF WFX from a native checkpoint. The fork also exposes RASSI WFX and an in-process AIM bridge. | Restricted SCF export is verified. A fresh RASSI control recovers the expected asymmetric H₂⁺ basin populations and retains a convergence warning. Each correlated or spin–orbit root needs explicit export and density verification. [RASSCF manual](https://molcas.gitlab.io/OpenMolcas/sphinx/users.guide/programs/rasscf.html), [RASSI manual](https://molcas.gitlab.io/OpenMolcas/sphinx/users.guide/programs/rassi.html) |
| Dalton | Molecular linear, quadratic and cubic response at supported theory levels, plus field and multiconfigurational calculations | Expanded WFX for supported state densities. A field-response map requires a field-dressed density or the corresponding response 1-RDM with its perturbation metadata. | Molecular WFX and AIM replays exist, with separate B₂⁻ fixtures for active-space 2-RDM and BIE. Validate each exported response-density order against its intended perturbation. [Dalton features](https://dalton.gitlab.io/daltonprogram.org/features/) |
| COLUMBUS | MRCI, MR-AQCC and spin–orbit CI for multireference states and dissociation | Root-specific natural orbitals and occupations, or a native density cube for an independent check. | Two water MRCI root WFX densities agree with native cubes to their printed precision on 729 points per root. Root 1 has three converged AIM basins. The validation data are kept outside this repository. Dissociation state tracking and transition densities remain open. [COLUMBUS](https://columbus-program-system.gitlab.io/columbus/columbus_main.html) |
| PySCF | Programmable molecular and periodic electronic structure with four-component Dirac–Hartree–Fock and molecular RDM controls | Expanded Gaussian WFX, AIM-H5, or direct C17 bridge data. The fork also exports spinors and selected active-space RDMs on supported multiconfigurational paths. Periodic density can be sampled into a CHGCAR grid. | Prior molecular WFX round trips and asymmetric topology checks passed. For later qualification, use a four-component reference and selected correlated pairs against native densities and the matching molecular and regional operator expectation. The fork's two built-in crystal models use their own densities. [PySCF user guide](https://pyscf.org/user/index.html) |
| MADNESS | Molecular electronic structure using adaptive real-space multiwavelets | Native density and spatial derivatives on the declared molecular domain. Pass the field directly to `aim_density_source` and archive the native state and resolution parameters. | For later qualification, check AIM topology and basin population closure on the converged native field. Compare Mulliken, Löwdin and IAO populations from the same state with AIM basin populations. Record projection bases and spilling. Each energy or response comparison requires the matching operator and sufficient native state data. [MADNESS methods](https://doi.org/10.1137/15M1026171) |
| CP2K | Large molecules, condensed phases and molecular dynamics using GPW or GAPW | Molecular WFX when k-point sampling is disabled. General periodic analysis can use cell and density grids, with the core treatment recorded. | The fork has an AIM bridge. The special Li and LiH branches use the library's model densities. General k-point WFX export is absent. [CP2K density output](https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/PRINT/E_DENSITY_CUBE.html) |
| Elk | All-electron FP-LAPW crystals, including spin–orbit coupling and noncollinear magnetism | Native `STATE.OUT` plus `GEOMETRY.OUT` for analytic density evaluation, or sampled `RHO3D.OUT` for grid analysis. | Current source is mirrored. Critic2 documents native reader tests through Elk 5.2.14. Check compatibility with 11.2.3 and validate the planned fcc Au AIM replay. [Elk](https://elk.sourceforge.io/), [critic2 field formats](https://aoterodelaroza.github.io/critic2/manual/fields/) |

| Independent analysis program | What it checks |
| --- | --- |
| Multiwfn | Molecular WFN/WFX topology, bond paths, atomic basins and integrated properties. Match the input field and refine tolerances for timing comparisons. [Multiwfn quick start](https://sobereva.com/multiwfn/misc/Multiwfn%20quick%20start.pdf) |
| critic2 | Molecular and periodic critical points, basins and integration, with multiple comparison algorithms and native Elk support. [critic2 manual](https://aoterodelaroza.github.io/critic2/manual/) |

For a molecular state, preserve the Hamiltonian, basis, root and symmetry, and archive the verified `.aimh5` (`aim_h5 v1.0`, containing geometry, orbitals/spinors, RDMs, `/integrals`, and `/aim` results) alongside its lossless `.wfx` companion.
A one-particle density supplies topology and basin populations. Correlated pair observables such as BIE require a matching
pair density or 2-RDM. A moving boundary or full current balance also needs the relevant time dependence and flux data.
For a crystal, preserve the cell, boundary conditions, density representation, core treatment and k-point sampling.

## Acceptance for an electronic state exported to AIM

A verified AIM result must bind to the density of the intended native state. Keep the original input and geometry,
the solver version and checkpoint, the method and Hamiltonian, and the state selection with each exported field.
For a correlated calculation, preserve the solver's root and symmetry, the electron count and spin convention,
the state-specific or ensemble weights, and whether the density is relaxed. Keep transition densities and response
derivatives explicitly labeled with their states or perturbations. Follow a dissociating state by overlaps between
geometries. For a degenerate block, preserve the block and record the state, projector, or ensemble used in AIM.

1. Identify the native density dataset and its basis and orbital ordering. Preserve the matching native state 1-RDM
   or natural orbitals and occupations. For spinor states keep the component convention and the property-operator
   picture-change convention, when applicable. For periodic states keep the cell, k-point weights, occupations and core treatment.
2. Reconstruct the field from the native data and check it against the AIM loader's field at off-nucleus points in
   several directions. Record the native electron count and the 1-RDM trace in its metric, component contributions,
   and the density discrepancies with their tolerances. Check phases, cross terms or spin components when the requested
   observable depends on them. For a proven import alias, record the occupied-field identity without claiming virtual-orbital identity.
3. Preserve the complete RDM hierarchy the host can provide, with a record for every rank and species tuple. For rank
   $k$, identify all $k$ particle legs, the basis and component on each leg, the exact bra/ket state, normalization,
   index ordering, trace and contraction checks. Preserve full 1-RDMs and matching same-species and mixed-species
   2-RDMs for BIE. Higher-rank joint RDMs are retained when available; never infer them from products of lower ranks.
   An active-space 2-RDM qualifies for full-space BIE only when inactive-space occupations and the exact reconstruction
   are carried and checked. Otherwise mark it active-only and report full pair BIE unavailable. Determinant-derived
   pair densities and density-functional reference densities carry explicit model/approximation labels and cannot be
   reported as exact correlated 2-RDMs. Preserve time dependence and current or stress data when the result requires a
   moving-surface balance. Report which observables the supplied data determine.
   In the raw-primitive in-process constructor, `check_unit_mos=1` also permits determinant exchange inference. A host
   must certify the reference as an actual determinant before enabling this flag. Orthonormal Kohn–Sham or correlated
   natural orbitals do not establish a physical pair density. For other multi-electron states, use `check_unit_mos=0`,
   verify the actual orbital metric independently, and preserve explicit pair unavailability or attach a matching
   state-specific pair representation with a successful setter. A population trace check alone does not certify
   orthonormal orbitals. The exact one-electron zero-pair construction is handled independently.
4. Store the `.aimh5` project container and/or validated field representation with `aim.result.v1` JSON and HDF5 (including `/aim/result_v1` + `/aim/arrays`). Bind the solver
   checkpoint, state identity, exported field, AIM library, and raw numerical evidence by digest. Archive AIM's
   topology and integration diagnostics separately from the state-export checks.
5. A successful solver run and agreement with an energy reference prove that the requested calculation ran.
   Leave the state export unresolved if the corresponding density is absent or its representation cannot be verified.
6. Qualify the requested observable against the RDM ranks and species sectors it uses. Record whether AIM evaluated
   an instantaneous 3D field, a stationary spacetime ridge, a time-dependent 4D event, or a joint configuration-space
   density. A relativistic input alone supplies no time derivatives. A trajectory event alone supplies no worldtube
   balance. Report any missing RDM, derivative, current, or flux and the resulting limit on the AIM result.
7. For each observable under test, archive the native value with the exact state, Hamiltonian, operator, units,
   and relevant conventions. Recompute the molecular value in AIM from the state and operator independently of both
   the native number and the AIM partition. Compute and sum the AIM regional terms, including the applicable pair,
   interbasin, and moving-boundary terms. Record all three signed residuals: AIM molecular minus native, regional sum
   minus AIM molecular, and regional sum minus native. Specify the tolerance for each residual before running the
   case, with the reference precision and regional integration error estimate or convergence evidence. All three
   checks must pass. Agreement with the native value through cancellation, copying a native number into an AIM
   result, or normalizing a regional sum to a target does not qualify. Report a missing independent AIM evaluator,
   missing regional term, or unmatched operator or convention as an unresolved observable. A host that solves with an approximated operator (for DIRAC, the default `LVCORR` treatment of
   (SS|SS)) must record that operator; AIM then evaluates it as the native operator and compares the host's energy manifest
   term by term. A host total that contains terms AIM does not evaluate (exchange-correlation functionals, embedding, solvent)
   is unresolved with those terms named.

For a four-component DCB Hamiltonian, qualify Gaunt and Breit retardation separately. The legacy LL/SL/SS/GT integral-class
record describes SCF class retention and Gaunt inclusion; GT does not establish a retardation term or full current-kernel
coverage. Exact AIM DCB energy needs the state-bound `<AIM Native 4C Operator Metadata>` record (CONVENTIONS.md 4.11.13),
including complete instantaneous G and retardation current kernels and a matching energy manifest. A DCB label without that
record stays unresolved. ChronusQ's current export contains global Gaunt/Gauge flags and the old four class bits, but no
independent retardation record or current-kernel coverage fields; do not qualify its existing DCB label as exact until the
host exporter writes those fields and a native term comparison passes.

For every `AIM_QC_<PROG>` integration, the qualification record enumerates native RDM ranks and species sectors as
`exact full`, `exact with explicit reconstruction`, `active-space only`, `model-derived`, or `unavailable`. Bind each
record to a stable file-local state ID and the native solver root, symmetry/irrep, spin sector, energy and ensemble
weight where supplied. Keep the WFX block ordinal separate from the solver root: a selector ordinal addresses a block in
its current file, while `<AIM WFX 1-RDM Provenance>` may retain the source-file ordinal for the primary orbital payload
after a rewrite stores the same density there. Provenance never selects an absent block, and a selector that chooses a
different valid legacy/archive RDM reports that current block's identity. A missing root-to-block map,
1-RDM/2-RDM state mismatch, unsupported species-pair sector, or unchecked contraction marks that observable
unresolved; it must not silently fall back to another root, state average, determinant exchange, or product of
marginals.

## Silent-failure classes in host exports

Every host surveyed for the 0.0.2 series had at least one way to hand AIM a result that looked valid and was not. Each class below
names what went wrong, an observed instance, and the export record or check that turns it into a named, testable gap.
A host integration is checked against every class before qualification; a class that does not apply is stated as such.

| Class | Observed instances | Required record or check |
| --- | --- | --- |
| 1. Operator label does not match the operator the solver used | DIRAC default 4c Hamiltonian drops (SS\|SS) and adds the classical LVCORR correction, and `.INTFLG` can drop (LL\|SS), all labelled `4C-DC` (8.1 Ha at c = 10, about 1e-5 Ha for light atoms at the default c); ChronusQ `DiracCoulombSSSS = false` and LLLL-only runs labelled `4C-DC` | `<AIM Two-Electron Integral Classes>` (LL SL SS GT) and `<AIM Small-Small Model>` with model charges and energy, written from the solver's final-iteration flags; operators the four classes cannot express get a non-DC label and no class record. An X2C one-electron operator, whose `2C-X2C` label covers the whole-molecule decoupling, the atom-local `ALH`, `ALU`, `DLH` and `DLU` schemes and the SNSO screenings of the spin-orbit term (different operators), is named by `<AIM One-Electron Operator>` (CONVENTIONS.md 4.11.15) |
| 2. Native total contains terms no record names | DIRAC `.ASHIFT` level shift (18.6 Ha), `.ONESYS` dropping e-e repulsion (0.63 Ha), point-charge pair repulsion counted by AIM but not the host (0.43 Ha); Dalton DKH (0.044 Ha), ECP (1.47 Ha), Gaussian nucleus, polarizable embedding; openLOWDIN quantum-nucleus kinetic, e-n and n-n terms (73.2 mHa) | `<AIM Native Energy Terms>` manifest (STATE, IDENTITY, `name value` lines summing exactly to the reported total, written only for the state it describes); AIM reconciles it term by term and reports every unevaluated nonzero term as unresolved by name |
| 3. Approximated integrals not declared | BAGEL 4c integrals are always density fitted (6.7e-5 Ha on HF/SVP); RI, Cholesky and ADMM in other hosts | `<AIM Two-Electron Approximation>` (method, auxiliary basis identity, robust flag); exact-integral terms gate at the molecular tolerance and the approximated term against a tolerance fixed beforehand from a convergence ladder |
| 4. State mislabelled or convergence asserted | DIRAC 2c KR-MCSCF state exported as an average-of-configuration SCF ensemble without its 2-RDM; Dalton MP2/CCSD labels on the SCF density; BAGEL and ChronusQ writing `converged = 1` unconditionally; Kohn-Sham exported as `RHF` | state catalog from solver flags (method, root, symmetry, energy, converged from the solver); correlated states export their own 1-RDM/2-RDM or keep the reference label; KS states carry the pair-density-unavailable tag |
| 5. Exported density is not the native density | PyBERTHA export up to 11 % off BERTHA's density with the check skipped on the plain-export path; pseudopotential valence densities (Quantum ESPRESSO) presented without the core; point-sampled all-electron grids (Elk) that cannot close the population at the cusp | a mandatory export-time comparison with the native density at off-nucleus points that refuses to write on failure; the core treatment declared (valence-only, PAW reconstruction, all-electron); native evaluators (analytic LAPW, multiwavelet callbacks) instead of sampled grids where cusps matter |
| 6. Format defects that block or corrupt loading | Dalton free-text and EFG rows inside the numeric `<External Electromagnetic Fields>` block; Elk grid datasets under names no AIM loader reads; response-property settings (`.LONDON`, `.B FREQ`) written as Hamiltonian fields | exact AIM-WFX-3.0 / AIM-H5 layouts, numeric-only numeric blocks, field records that describe Hamiltonian perturbations only; `aim inspect` and an `.aimh5` -> WFX -> `.aimh5` round trip in the host's own tests |

A campaign marks a molecule `completed` only if `aim verify --audit` reconciles every manifest term or names the
unresolved ones. Regional closure against AIM's own molecular value cannot detect classes 1-3, because both sides omit
the same term; only comparison with the native value can.

### What each wavefunction representation can supply

| Representation (examples) | Exact density route | What AIM can claim once the classes above are closed |
| --- | --- | --- |
| Gaussian scalar orbitals or density matrix (PySCF, Dalton, LSDalton, openLOWDIN BOA, CP2K molecular) | primitives + MO coefficients or AO density matrix | topology, basins, populations, kinetic energies; basin interaction energies when a pair density is exported (determinant, or the state's 2-RDM) |
| Gaussian two- and four-component spinors (DIRAC, ChronusQ, BAGEL, PyBERTHA) | large and small component spinors, Kramers 1-RDM | J0 topology and basins; native-operator component-sum basin energies when the operator record and manifest are present; canonical `punctured_maxwell_field` covers supported exact stationary states (a determinant, or a state whose exported exact active 2-RDM is loaded with its active cumulant; a host that declares the pair density unavailable, as a RASCI export without a 2-RDM does, is refused) with verified (J^0) ownership, full matched native operator/manifest, independent closure and adaptive regional estimates, including one-basin and orbital-certified mirror controls; the field rows omit atomic-overlap AOM quantities; X2C picture-changed states are density-only unless the picture-change operator is exported |
| Multicomponent quantum nuclei (openLOWDIN APMO/NEO) | electronic and nuclear species orbitals and RDMs | species marginals and Gamma_MC topology; multicomponent basin interaction energies with the four-part reporting of AGENTS.md item 9 |
| Multiwavelet density (MADNESS) | in-process `aim_density_source` with derivatives | density observables directly; energies need exported orbitals and exchange data |
| Plane-wave valence grids (Quantum ESPRESSO, CP2K periodic) | FFT grid density with cell and k-point weights | valence-only observables declared as such; all-electron claims need PAW reconstruction |
| All-electron LAPW (Elk) | muffin-tin radial functions x spherical harmonics + interstitial plane waves | all-electron periodic topology and closure through a native evaluator; sampled grids are not sufficient |

## Kohn-Sham exchange-correlation definition (1.1.0)

A Kohn-Sham state has no physical pair density (silent-failure class 4), so a host that exports one writes `<AIM Pair Density Unavailable>` and, until 1.1.0, aim refused basin interaction energies for it (`bie_reason=declared_by_host`). The energy of such a state is still a sum of terms that aim can partition, $E = T_s + V_{ne} + J + E_{xc} + V_{nn}$: $T_s$, $V_{ne}$, $J$ and $V_{nn}$ come from the orbitals as for any determinant, the exact-exchange part of $E_{xc}$ is the determinant exchange of the Kohn-Sham orbitals scaled by the host's exact-exchange coefficient, and the semilocal part is a local energy density. The last two need the host to say which functional it evaluated. A host writes one record for that, the **functional definition**, and aim partitions the state as a Kohn-Sham model (`xc_tier = AIM_XC_KS_DFT`), never as an exact 2-RDM state and never as Hartree-Fock.

**The WFX record.** Top level, any file kind with a scalar one-component density:

```
<AIM Exchange-Correlation Functional Definition>
 VERSION 1
 NAME B3LYP
 EVALUATOR libxc 7.0.0
 SPIN_FORM collinear
 EXACT_EXCHANGE 2.00000000000000011e-01 0.00000000000000000e+00 0.00000000000000000e+00
 EXCHANGE_IN_TWO_ELECTRON 1
 QUADRATURE in-house Becke-partitioned grid, 99 radial x 302 angular points per atom
 COMPONENT 1 8.00000000000000017e-02 XC_LDA_X
 COMPONENT 106 7.20000000000000018e-01 XC_GGA_X_B88
 COMPONENT 8 1.89999999999999991e-01 XC_LDA_C_VWN_RPA
 COMPONENT 131 8.09999999999999965e-01 XC_GGA_C_LYP
</AIM Exchange-Correlation Functional Definition>
```

| Key | Content | Rule |
| --- | --- | --- |
| `VERSION` | `1` | required, once; another value is read as an unsupported definition, never as version 1 |
| `NAME` | the host's name for the functional, rest of the line | informational, optional, at most 95 characters kept |
| `EVALUATOR` | what evaluated the energy density, rest of the line (`libxc <version>`, `exchcxx-libxc`, `exchcxx-builtin`, ...) | required, once; a record of provenance, not used to choose a formula |
| `SPIN_FORM` | `collinear` or `noncollinear` | required, once. `collinear`: the density functional is a function of the spin densities and their gradients, $\rho_\alpha,\rho_\beta,\sigma_{\alpha\alpha},\sigma_{\alpha\beta},\sigma_{\beta\beta}$ (restricted and unrestricted Kohn-Sham). `noncollinear`: a generalized or two-component state whose spin axis varies in space; aim refuses it |
| `EXACT_EXCHANGE` | three finite reals $\alpha,\beta,\omega$ | required, once. The exact-exchange operator of the host is $[\alpha + \beta\,\mathrm{erfc}(\omega r_{12})]/r_{12}$, the convention of libxc (`xc_hyb_cam_coef`): $\alpha$ is the long-range coefficient, $\alpha+\beta$ the short-range one. A global hybrid has $\beta = \omega = 0$ and $\alpha$ its exact-exchange fraction (B3LYP 0.2, PBE0 0.25, BHandH 0.5); a pure functional has all three zero |
| `EXCHANGE_IN_TWO_ELECTRON` | `1` or `0` | required, once. `1`: the host's `two_electron` term in `<AIM Native Energy Terms>` holds the Coulomb energy and the exact-exchange energy above, so its `exchange_correlation` term is the semilocal part alone (ChronusQ). `0`: the host's `exchange_correlation` already holds the exact-exchange energy; aim 1.1.0 refuses that convention |
| `QUADRATURE` | rest of the line | optional: the host's numerical integration of the semilocal energy (grid, radial and angular sizes, weight scheme), the reference precision of its `exchange_correlation` term |
| `COMPONENT` | `<libxc number> <coefficient> <name>` | one line per leaf functional, at least one, at most 16. The semilocal energy is $E_{xc}^{\mathrm{sl}} = \sum_k c_k \int \rho\,\varepsilon_k(\rho_\alpha,\rho_\beta,\sigma_{\alpha\alpha},\sigma_{\alpha\beta},\sigma_{\beta\beta})\,d^3r$, $\varepsilon_k$ the energy per particle of the libxc functional of that number (`exc`, polarized input) and $c_k$ the coefficient. The number is that of a leaf functional (a libxc mixture such as `HYB_GGA_XC_B3LYP` is expanded with `xc_aux_func_ids` and `xc_aux_func_weights`, recursively, and the weights multiplied). A host kernel that has no libxc number is written with number `0` and its own name; aim refuses it by name |

The record is read whole or refused: a value that is not a finite number, a missing required key, a key given twice, an unclosed block or a `COMPONENT` line with the wrong number of fields is `AIM_ERR_PARSE` (`aim_last_error_detail` names the line), and a block given twice is refused. A key aim does not know is not a parse error: the record loads and is named unsupported (`ks_definition_unknown_key`), so a later producer can extend it. AIM-H5 keeps the group `/system/xc_definition`: `version` (int32), `name`, `evaluator`, `spin_form`, `quadrature` (string scalars), `exact_exchange` (float64[3]), `exchange_in_two_electron` (int32), `component_libxc_id` (int32[n]), `component_coefficient` (float64[n]), `component_name` (string array, one row per component), and `unknown_keys` (a string scalar, present only when the record carried a key aim does not know). A WFX written from an AIM-H5 carries the record again, and an `.aimh5` -> WFX -> `.aimh5` round trip keeps every field to the digits written.

**What the host must guarantee.**

1. The record describes the functional that produced the energy of the file, read from the objects the solver evaluated (the libxc handles, the kernel list of the integrator), and not from the method label. Where the solver has a second code path (ChronusQ: the in-house libxc engine and the GauXC engine with its ExchCXX kernels, which define B3LYP, BHandH and CAM-B3LYP in their own tables), the record is written from the path the run used.
2. Before it writes the record the host evaluates the expanded definition and its own evaluator at a probe set of $(\rho_\alpha,\rho_\beta,\sigma_{\alpha\alpha},\sigma_{\alpha\beta},\sigma_{\beta\beta})$ and compares them; a difference above $10^{-10}$ relative refuses to write the record (the file is still written, without it, and the host says why on its own error stream). This is the check of silent-failure class 5 applied to the functional.
3. `exchange_correlation` of `<AIM Native Energy Terms>` is the semilocal energy of the record, evaluated on the host's own grid from the converged density that the file's orbitals give, and `two_electron` holds $J$ and the exact exchange (`EXCHANGE_IN_TWO_ELECTRON 1`). The manifest identity says so (`total = nuclear_repulsion + one_electron + two_electron + exchange_correlation`).
4. A record is written for a state whose density is that of its Kohn-Sham determinant (a converged restricted, unrestricted or generalized SCF), whether or not the host also writes its energy manifest: a two-component or four-component state carries it with `SPIN_FORM noncollinear` so that aim can name the refusal. A real-time frame, a correlated root, a state with quantum species and a dispersion or embedding term outside the record carry no record (a state with quantum species is still named `ks_multicomponent_neo_unsupported` by aim from its `<Non-BO Quantum Species>`); the term stays named unevaluated in the audit. A state with a one-electron operator that is not the nonrelativistic one and that the file does not declare (a one-component scalar X2C or DKH) carries no record either: aim reads the operator from the file, so a record next to an undeclared operator would be a model of another problem.
5. A host that cannot state any of this omits the record. It never writes a guess, and it keeps `<AIM Pair Density Unavailable>`.

**What aim does with it.** aim 1.1.0 evaluates the semilocal energy density for these leaf functionals, all from the published formulas, in pure C17 (`include/aim/ks_dft.h`):

| libxc number | name | kind |
| --- | --- | --- |
| 1 | `XC_LDA_X` | Slater exchange, spin-scaled |
| 7 | `XC_LDA_C_VWN` | Vosko-Wilk-Nusair fit V (Ceperley-Alder parameters, spin stiffness interpolation) |
| 8 | `XC_LDA_C_VWN_RPA` | Vosko-Wilk-Nusair with the RPA parameters and the $f(\zeta)$ interpolation |
| 101 | `XC_GGA_X_PBE` | Perdew-Burke-Ernzerhof exchange |
| 106 | `XC_GGA_X_B88` | Becke 1988 exchange |
| 130 | `XC_GGA_C_PBE` | Perdew-Burke-Ernzerhof correlation (modified PW92 local part) |
| 131 | `XC_GGA_C_LYP` | Lee-Yang-Parr correlation (Miehlich form) |

A definition is **supported** when every component number is in this list, `SPIN_FORM` is `collinear`, `EXCHANGE_IN_TWO_ELECTRON` is 1 and $\beta=\omega=0$. Then aim builds the Kohn-Sham model: the determinant exchange cumulant of the orbitals scaled by $\alpha$, the Coulomb field of the density, and $E_{xc}^{\mathrm{sl}}$ integrated over every basin with the same adaptive rays as the other basin channels. Every other definition is refused by name, never replaced by a neighbour. A Kohn-Sham file that carries no record keeps the reason of 1.0.0 (`exchange_correlation_functional`, `declared_by_host`), so the exports of hosts that do not write it read as before:

| `bie_reason` / `pair_density_reason` | cause |
| --- | --- |
| `ks_definition_unknown_key`, `ks_definition_version_unsupported` | the record has a key or a version aim does not know |
| `ks_component_<libxc number>_not_implemented` | a leaf functional outside the table above (`ks_component_0_not_implemented` for a host kernel without a number) |
| `ks_range_separated_exchange_not_implemented` | $\beta\ne0$ or $\omega\ne0$ (CAM-B3LYP, HSE06, LC-$\omega$PBE, $\omega$B97X); named before the components, whatever they are |
| `ks_noncollinear_spinor_functional_unsupported` | `SPIN_FORM noncollinear`, or a two-component Kohn-Sham file |
| `ks_manifest_exchange_convention_unsupported` | `EXCHANGE_IN_TWO_ELECTRON 0` |
| `ks_multicomponent_neo_unsupported` | a state with quantum species (NEO) or an electron-proton correlation kernel |
| `ks_one_electron_operator_not_evaluated` | the file declares a one-electron operator that is not the nonrelativistic one (`<Relativistic Hamiltonian>` or `<Model>` naming X2C, DKH, ZORA, a four-component method): the model is the all-electron nonrelativistic Hamiltonian of the orbitals and could not close against the host's terms. A pseudopotential or an ECP keeps its own reasons, `pseudopotential` and `effective_core_potential` |

`aim verify --audit` prints `pair_density=model pair_density_model=ks_functional` and `xc_functional=<NAME>` for a supported state, closes the regional sum against the Kohn-Sham total (`energy_closure=`), and compares `exchange_correlation` with the host's term next to the four other terms (`dE_exchange_correlation=`). The exchange-correlation term is a quadrature, so its residual limit is not the $10^{-6}$ hartree of the analytic terms: CONVENTIONS.md 4.11.14 states the limit and why. A Kohn-Sham result is never reported as an exact pair-density result, and the comparison route `topological_component_sum` is refused for it (`ks_component_sum_partition_unsupported`).

## Coupled-cluster densities (1.1.0)

A coupled-cluster state has a one-particle density (1.1.0) and, from 1.1.1, a pair density where its host forms one: ChronusQ forms the blocks $\gamma_{ij}$, $\gamma_{ia}$, $\gamma_{ai}$ and $\gamma_{ab}$ of $\langle L|e^{-T}a_p^\dagger a_q e^{T}|R\rangle$ (the ground state with the Lambda amplitudes as $L$, an EOM root with its left vector) and, for the CCSD ground state and the EOM-CCSD excitation-energy roots, all sixteen blocks of $\langle L|e^{-T}a_p^\dagger a_r^\dagger a_s a_q e^{T}|R\rangle$ (CCSDPair.hpp: the T2-only blocks, the exact T1 similarity transformation, and for a root the exact derivative of the polynomial in the amplitudes). Before 1.1.0 such an export had to call its density `CI_UNRELAXED`, which says that a variational wavefunction produced it and that an active 2-RDM may accompany it; a file that named the true kind was refused by the scalar loader and read by the two-component loader without its state binding. The vocabulary of CONVENTIONS.md 4.9 now has `CC_LAMBDA_UNRELAXED` (a ground state) and `EOM_CC_UNRELAXED` (an EOM state), and the host writes them in the catalog link, the generic tensor record, the coverage entries and the legacy `<RDM Block>` or `<KRDM Block>` header alike.

**What the host must guarantee.**

1. The stored matrix is the Hermitian part of the host's density, with trace $N$ (the electron count of the file, which for a calculation that adds electrons to its reference, ChronusQ `NEVARIATION`, is the count of the calculated system), exactly Hermitian for a spinor 1-RDM. The host compares the dipole of that matrix, and of the natural orbitals it writes, with the one its own coupled-cluster code contracts from the original blocks, and refuses to write the density when they differ.
2. The coverage reason of the rank-one entry states that the density is unrelaxed, that it is the Hermitian part, the norm of the part dropped, the extreme eigenvalues of the stored matrix and of the natural occupations with the number outside $[0,1]$ or $[0,2]$, and the convergence of every solve behind it. Natural orbitals and occupations are written as computed, never clipped: a coupled-cluster density need not be N-representable (a ChronusQ EOM root of a cation-referenced sodium atom has spin-orbital eigenvalues from -0.040 to 1.040, and aim analyses it as stored).
3. The pair density, when the host forms it, is written as CONVENTIONS.md 4.9 states: the Hermitian part $(P+P^\dagger)/2$ of the raw density in the legacy block of the ordinal of the state's 1-RDM and as the generic record and link of the same kind (rank-two coverage `AVAILABLE`, with the norm of the part dropped, the trace and the partial-trace residual in the reason); the raw density as an archive record of kind `<KIND>_RAW` with no link, no coverage entry and no legacy block; for a two-component state of a spin-free Hamiltonian, the declaration `<AIM Spin-Free Image>` and the scalar image (real natural orbitals of the charge density, spin-summed 1-RDM and pair) in the legacy scalar sections. The host checks the tensor before it writes it (trace $N(N-1)$, partial trace against the stored 1-RDM, exchange symmetry, the one-particle density of its own pair construction against the one its one-particle code formed) and writes the pair only of the selected state of a file, each state with a density having a file of its own. When it does not form the pair, the rank-two entry is `UNAVAILABLE` (the selected state) or `NOT_EXPORTED` (the pair of another state is in its own file) with a stable code, the file carries `<AIM Pair Density Unavailable>`, and aim derives the same from the missing block.
4. `converged` is the state of the solves, not a solver's success bit: the last iteration of the cluster amplitudes, of the Lambda equations and of the left and right EOM vectors must meet the host's default thresholds, whatever criterion the input set. A restart whose input sets a threshold no iteration can miss (`ETOL = 1e+2`) did not converge its Lambda equations, and its states carry `converged = 0`; aim then reports `state_converged=0`, and the audit stays `partial` (the audit section above).
5. States whose density the host does not form (an IP, EA or DIP state, a CCSDT state, a core-valence root) are catalog records with `UNAVAILABLE` rank-one coverage and the reason; the selected state of such a file is the reference determinant under its own label, never the cluster method that computed something else.

**What aim does with it.** The kinds (1.1.0) are accepted by the state selectors of the scalar and the two-component loaders, by the identity selectors and by the MCP tools; a rewritten WFX keeps them in `<AIM WFX 1-RDM Provenance>`. From 1.1.1 a state of either kind has the pair its host wrote for it, of the same kind and ordinal, and nothing else: no determinant exchange, no CI active 2-RDM, no pair of another kind is attached. With the pair, `aim run --bie auto` partitions the state (`bie_status=available`) and the audit closes the regional sum against the host's coupled-cluster energy (`energy_closure=`); the audit also prints `cc_pair=hermitian_part_of_raw` with the anti-Hermitian norms measured on the raw record (`cc_pair_antihermitian_max=`, `cc_pair_antihermitian_fro=`), the residual of the stored block against the Hermitian part of the raw one (`cc_pair_hermitian_residual=`), and `cc_pair_n_representability=not_required`: the unrelaxed Lambda density is not N-representable or positive in general, and aim does not ask it to be (the closure is of the coupled-cluster energy). Without a pair, `bie_status=unavailable` with `bie_reason=declared_by_host` (scalar) or `field_pair_density_unsupported` (two-component), and `energy_closure=unavailable`. A two-component file that declares its spin-free image (`<AIM Spin-Free Image>`, which a host writes only for a state of the kinetic plus nuclear-attraction operator) is analysed as the scalar state it declares, through the scalar route and its regional BIE, in the WFX and in the AIM-H5 container alike (the image is in the scalar groups and the declaration in `/system/spin_free_image_*`); a two-component state without the image has its pair read by the spinor loader, whose route partitions Dirac operators only (`field_operator_unresolved`, `x2c_operator_not_partitionable`). When the file carries a native energy manifest, the molecular route compares `nuclear_repulsion`, `one_electron` and, with the pair, `two_electron` (`native_terms_source=analytic_nonrelativistic_coulomb`); without it the route compares the terms that need only the 1-RDM, `nuclear_repulsion` and `one_electron` (`native_terms_source=analytic_density_terms`), and names `two_electron` unevaluated (`native_terms_unevaluated=two_electron`); the two-component route compares `nuclear_repulsion` alone (`native_terms_source=analytic_partial`) and names `one_electron` and `two_electron` unevaluated. A state whose host withholds the manifest has `native_terms=unresolved` with `native_terms_reason=host_energy_manifest_absent`: ChronusQ withholds it for the states of density-fitted and Cholesky runs (an exact-integral evaluation cannot reproduce their energy) and of core Hamiltonians that are not spin-free scalar operators (X2C among them).

## Two records of a WFX that the import keeps (1.1.1)

The import of a WFX to AIM-H5 (`aim_wfx_to_h5`, and every command that reads a WFX through a container) carries two records that a host writes beside its state, so that the container of the WFX and the host's own container of the same state say the same thing. Neither record changes a value or a refusal of the analysis of the density; both are read where a state is labelled or where its time is read (CONVENTIONS.md 4.4).

| Record | Spelling aim reads | What a host must write | Where the container holds it |
| --- | --- | --- | --- |
| velocities of the nuclei | `<Nuclear Velocities>` (the format), or `<Nuclear Velocities AU>` (ChronusQ's spelling of it) | $3N_{\mathrm{atoms}}$ reals in bohr per atomic unit of time, in the atom order of the file; both tags in one file must be equal | `/geometry/nuclear_velocities_au` |
| provenance of the active pair | `<AIM Active 2-RDM Provenance>` with `<basis_scope>`, `<full_space_reconstruction_supported>` (0 or 1) and `<reconstruction>` | once per file, after the active pair blocks, whenever the host exports an active pair; `1` only for a pair that the host verified to reconstruct the pair of the whole space | `/rdm/kramers_active_2rdm` and `/rdm/active_2rdm`: `state_id`, `basis_scope`, `basis_scope_by_block`, `full_space_reconstruction_supported`, `reconstruction` |

A record that is absent says nothing: a file without velocities is a stationary geometry, and a file without the provenance leaves the reconstruction of the pair unrecorded, and the import writes neither a zero velocity nor a flag of 0. A record that cannot be read refuses the import with `AIM_ERR_PARSE` (the two velocity tags disagree, a block of the wrong length, a flag that is not 0 or 1, no scope). The `state_id` of a block is the state of the rank-two `RDM_BLOCK` link of the catalog whose WFX ordinal and density kind are the block's; a host that wants its blocks tied to their states writes the catalog (CONVENTIONS.md 4.9). A host observation of 1.1.1: ChronusQ writes `<Nuclear Velocities AU>` inside the block of the external-field frame, so that a Born-Oppenheimer trajectory point with no external field has the velocities in its AIM-H5 export (`/geometry/nuclear_velocities_au`) and none in its WFX; the WFX of such a point states a stationary geometry. The velocities belong to the state and not to the field frame, and a host writes them whenever it knows them.

## The active space of each particle species (1.1.1)

A CI over several kinds of particle, the electrons and the quantum nuclei of a NEO calculation, runs over the product of their spaces. Whether it is the full CI of those spaces cannot be read from the electronic space alone: each species has orbitals that its CI includes or leaves out, and particles that are in its active space or in an inactive orbital. A host that runs such a CI writes the record `<AIM Species Active Spaces>` (CONVENTIONS.md 4.4, item 5c), one `<AIM Species Active Space Record>` for the electrons (symbol `electron`) and one for each species of `<Non-BO Quantum Species>` (by its `<Species Symbol>`), each stating the orbitals of the whole space of the species, the orbitals of its active space, its particles and the particles that are active. For the NEO-FCI of HD+ in one electronic space of 20 spinors and nuclear spaces of 4 functions for each of H and D, whole and with every particle active:

```
<AIM Species Active Spaces>
<AIM Species Active Space Record>
<AIM Species Symbol>
 electron
</AIM Species Symbol>
<AIM Species Orbitals>
 20
</AIM Species Orbitals>
<AIM Species Active Orbitals>
 20
</AIM Species Active Orbitals>
<AIM Species Particles>
 1
</AIM Species Particles>
<AIM Species Active Particles>
 1
</AIM Species Active Particles>
</AIM Species Active Space Record>
<AIM Species Active Space Record>
<AIM Species Symbol>
 H
</AIM Species Symbol>
<AIM Species Orbitals>
 4
</AIM Species Orbitals>
<AIM Species Active Orbitals>
 4
</AIM Species Active Orbitals>
<AIM Species Particles>
 1
</AIM Species Particles>
<AIM Species Active Particles>
 1
</AIM Species Active Particles>
</AIM Species Active Space Record>
<AIM Species Active Space Record>
<AIM Species Symbol>
 D
</AIM Species Symbol>
<AIM Species Orbitals>
 4
</AIM Species Orbitals>
<AIM Species Active Orbitals>
 4
</AIM Species Active Orbitals>
<AIM Species Particles>
 1
</AIM Species Particles>
<AIM Species Active Particles>
 1
</AIM Species Active Particles>
</AIM Species Active Space Record>
</AIM Species Active Spaces>
```

The counts of a record are in the unit in which the host counts its orbitals (spatial orbitals for a spin-free CI, spinors or spin orbitals for a spinor CI), the same for the two orbital numbers of one record, and its particle count is the state's own (`<Number of Electrons>`, `<Species Particle Count>`). A host writes the record for every species of the state or for none: the stamp (CONVENTIONS.md 4.13.2) calls the state the full CI of the basis only when the record of every species, and the record of the electrons (or, for the electrons alone, the maps of the RDM basis and the size of the active pair block), state that the whole space is active with every particle, and the method label is a complete-active-space or full-CI label. One species without a record leaves the state at the pair of the space it covers (`exact_active_2rdm:species_mixed` with the electron-nucleus pair block, `unrecorded` without it). A record that contradicts the file (a symbol that is neither `electron` nor a species of the file, a particle count that is not the state's, a number out of range, a symbol twice) refuses the import with `AIM_ERR_PARSE`, and a container whose group `/system/species_active_spaces` contradicts the state is read by the stamp as having no record, while its conversion to a WFX (and so every load that goes through it) refuses it with `AIM_ERR_PARSE` when the group does not read as the record at all. aim does not guess a space from the number of primitives of a species or from its natural orbitals: those are the basis, and the record is what the CI ran over.

## The theory stamp: what an export must state (1.1.1)

`aim verify --audit` and `aim inspect` print, and `aim run` stores as `/aim/theory_cell`, the cell of the state in the coordinate space of the theory and the chain of limits and approximations that reach it (CONVENTIONS.md 4.13). The stamp is read from the records of the export and says `unrecorded` where the export is silent, so a host's exports show, entry by entry, what they leave out. The table says which record closes which entry. Nothing here asks a host for a value that it does not know: a host that does not know writes no record (CONVENTIONS.md 4.11, "Absence is not agreement"). The `THEORY_CELL` line has a `pair_density=` token of its own, the coordinate of the stamp; the `pair_density=` of the audit (`model` for a Kohn-Sham state, above) is on the `AUDIT` line, and a parser of the audit reads that line.

| `unrecorded` entry | The record that states it | Where it is specified |
| --- | --- | --- |
| `pair_density` | `<AIM Exchange-Correlation Functional Definition>` (Kohn-Sham); the rank-two `<AIM RDM Coverage Record>` of the selected state with its status, and the sizes of its active space (the `<AIM Species Active Spaces>` record of the electrons, else the active-to-parent map of the RDM basis maps), which decide the full CI (`exact_fci`) against the active-space CI; for a state with quantum species, the record of the active space of each species (`<AIM Species Active Spaces>`, below); `<AIM Pair Density Unavailable>` when there is none; the full-space reconstruction flag of the active pair (`<AIM Active 2-RDM Provenance>`, above); a Hartree-Fock `<Model>` for a determinant | 4.11.14, 4.4 |
| `method` | `<Model>`, or the `AIM Method` of the state catalog | 4.4 |
| `coulomb` | `<AIM Native Energy Terms>` with a `two_electron` term, `<AIM Two-Electron Integral Classes>` (four-component), `<AIM One-Electron Operator>` (X2C) | 4.11.1, 4.11.2, 4.11.15 |
| `gaunt`, `ssss` | `<AIM Two-Electron Integral Classes>` (GT and SS bits); `<AIM Native 4C Operator Metadata>` | 4.11.2, 4.11.13 |
| `breit` | `RETARDATION_INCLUDED` of `<AIM Native 4C Operator Metadata>`; a `4C-DCB` label and the GT bit do not state it | 4.11.13 |
| `finite_nucleus` | `<Nuclear Charge Distribution>` and `<Nuclear Gaussian Exponents>` | 4.11.5 |
| `static_E`, `static_B` | an `<External Electromagnetic Fields>` record, zeros included, and `<London GIAO Flag>` | 4.12 |
| `ri_cholesky` (`twoe`) | `<AIM Two-Electron Approximation>` when the operator is approximated. No record can state that it is exact; AIM-WFX-3.0 reads the absence of the block as exact and the stamp does not | 4.11.4 |
| `qed_vp`, `qed_se` (`qed`) | none exists in AIM-WFX-3.0 or AIM-H5: every state stamps `unrecorded` until a record is defined | 4.13.3 |
| `c` | `<Speed of Light au>`, or the second field of `<Relativistic Hamiltonian>`; the `C_AU` of the X2C record | 3.2, 4.11.15 |
| `basis` (the name) | none exists: the shell archive records the primitives and their contractions, not the name of the set | 4.4 |
| `producer` | the second field of `<AIM Extended WFX Version>` (a host's name; `libaim` is the converter) | 4.11 |

The census of CONVENTIONS.md 4.14 (`tools/build_theory_census.sh`) counts these entries over the exports of every host, per host and per coordinate, and names the record that would close each one. A host sees in the next census which of its entries a new record has closed.

## Common WFX writer adoption

The molecular target is [AIM-WFX-3.0](CONVENTIONS.md#44-aim-wfx-30-extended-tags). Assess each native and
checkpoint writer separately. A version header identifies the interchange layout. The state evidence above
establishes what the output represents.

When a host has its native contracted or uncontracted shell scheme, preserve it beside the required unrolled WFX
primitive arrays using the AIM Basis Shell Archive tags in CONVENTIONS.md. A direct in-memory bridge attaches the
same data with `aim_wfn_set_basis_shells`; the archive is descriptive and must not alter the density or MO coefficients.
Do not reconstruct a source contraction scheme from flattened WFX primitives when the host did not supply it. Each
host route that exports the archive must compare its shell metadata and reconstructed AO/MO density against that
host's native basis and state.

| Producer route | Current interchange |
| --- | --- |
| DIRAC native Fortran | Writes both `AIM-WFX-3.0` and `PGA-WFX-2.0` headers. |
| DIRAC checkpoint converter | Writes the legacy header and appends typed provenance for supported selected spinor densities. Harmonize with the native writer after checking the selected-state replay. |
| Dalton native AIM writer | Writes both headers. Qualify supported response and correlated-state data separately. |
| OpenMolcas RASSI native writer | Writes both headers and explicit primitive powers. |
| OpenMolcas checkpoint converter | Writes the legacy header. Compare primitive and selected-state payloads with the native route before qualifying the current header. |
| PySCF writer and CP2K molecular bridge | Write `AIM-WFX-3.0`. Use matched native density controls for each supported solver path. |
| COLUMBUS proof of concept | Ordinary WFX from root-specific natural orbitals with a digest-bound native state and density validation. A native common-format exporter remains open. |
| Elk and general periodic CP2K | Preserve the native periodic density or a qualified grid with cell, k-point and core metadata. Use the same provenance and result checks. |

## New integrations on `aim` branches

NWChem, Octopus, ChronusQ, CNEO PySCF, Quantum ESPRESSO and Psi4 each have a first native-state qualification target.
The [integration roadmap](https://github.com/ecbrown/AIM/blob/aim/QC_INTEGRATION_ROADMAP.md) covers both
faithful WFX export and direct calls to libaim. Numerical grid fields retain their native representation and
boundary metadata. Verify the two routes against the same native density wherever both are available.

## Elk branch and mirrors

The checkout is the Elk repository, on `aim`. GitHub, GitLab and the local Gitea mirror all carry `aim` and
`upstream-release` at signed commit `5c9d3b20b5bb28c2deb777bcd9621c000159a593`. The [official Elk 11.2.3 source release](https://sourceforge.net/projects/elk/files/elk-11.2.3.tgz/download)
has SHA-256 `7bd2c32d59ac6b2e6a1d605e6800f45fe0c505e3263e1f90fa2463c7c972421b`. All 1,620 release files match the
imported Git tree by file content and executable mode. Import future verified official archives into `upstream-release`
and merge the new release into `aim` so downstream changes can be compared against each upstream snapshot.

## Interface version and migration from 0.0.1

Hosts branch from the `v0.0.2` tag and freeze the interfaces they use there. `include/aim/export.h` (and the hosted
`aim.h`) define `AIM_VERSION_MAJOR`, `_MINOR`, `_PATCH` and `_TWEAK` (0 for a release, `n` for a patch
release `0.0.2.n`), `AIM_VERSION_NUMBER` (`1000000 * MAJOR + 10000 * MINOR + 100 * PATCH + TWEAK`: 0.0.2 is 200, 0.0.2.1 is
201), `AIM_VERSION_AT_LEAST(major, minor, patch)` and `AIM_VERSION_STRING` as plain literals that work in `#if`,
`static_assert` and `_Static_assert`, in a modular and in a hosted build and in C++17. At run time `aim_version()` returns the
`AIM_VERSION_NUMBER` of the library, `aim_version_string()` its string and `aim_version_major/minor/patch/tweak()` the parts.
`AIM_VERSION_STRING` is the one formatter of the version, three parts for a release and four for a patch release: `aim --version`,
the `engine_version` of the run summary and of `/aim`, the `version` of the container JSON, the MCP and HTTP replies and the manual
print that string and no other (`c_version_tweak_*` compile the macros of a header with a tweak, `c_version_sites` finds a source
that formats the parts itself). The ES-HDF layout written by `aim_h5_export_eshdf` keeps its three-integer application version,
which the layout defines. A bridge pins the oldest release it was written for and refuses a library of another release:

```c
#if !AIM_VERSION_AT_LEAST(0, 0, 2)
#  error "this bridge needs aim 0.0.2 or later"
#endif
/* shared libaim only; a hosted bundle is compiled with its own header */
if (aim_version() != AIM_VERSION_NUMBER) { /* report both numbers and stop */ }
```

A host that qualifies records the `AIM_VERSION_STRING` it ran against in its receipts. The edit list for a
bridge written against 0.0.1 (changed argument lists, the IQA to BIE renames, structures that changed layout, new defaults) is
[docs/migration-0.0.1-to-0.0.2.md](docs/migration-0.0.1-to-0.0.2.md); a Fortran `interface` block is not checked by a compiler
and needs the same edits.

When a host mirrors an AIM C result structure in `BIND(C)`, `ctypes`, or another foreign-function interface, update the mirror
with the exact hosted header, including appended fields such as `aim_atom_result.host_basin`. Before passing a foreign array
to AIM, verify its element size and field offsets against C `sizeof` and `offsetof` for that build, using the host's corresponding
layout queries (for example Fortran `c_sizeof` and `c_loc`). Refuse a layout mismatch before allocation or transfer. Keep the
integer-width model and version pin in the receipt. An old C bundle and its old mirror can be internally consistent even when
that mirror cannot safely consume the current header. Use current BIE names in new exports and keep IQA spellings confined
to documented historical data readers, compatibility aliases, and the walled-off literature comparison APIs.

## Vendoring the hosted bundle

Every host takes the hosted `aim.h` and `aim.c` the same way, from an aim build with `tools/vendor_hosted_aim.sh` (POSIX `sh`; it needs
one of `sha256sum`, `shasum`, `cmake` or `openssl` for digests, and `git` only to record the commit):

```sh
cmake --build <aim build> --target aim_hosted_bundle
sh tools/vendor_hosted_aim.sh --build-dir <aim build> <directory of the host source tree that holds aim>
sh tools/vendor_hosted_aim.sh --verify <that directory>
```

It writes four files into the directory and nothing else:

| File | Content |
| --- | --- |
| `aim.h`, `aim.c` | the bundle of the build, byte for byte |
| `aim.LICENSE` | the MIT license text of aim, which travels with every copy of the bundle; it is not called `LICENSE`, which a host tree already has |
| `aim.manifest` | `aim_version`, `aim_int_model` (`ILP64` or `LP64`), `aim_source_commit`, `aim_source_tree` (`clean`, `dirty` or `unknown`) and the sha256 of the three files above, in `sha256sum` format |

The script refuses, with exit status 2 and nothing copied, when the bundle is stale. The generator (`tools/bundle_hosted_aim.cmake`) writes
`hosted/aim_bundle_inputs.txt` beside the bundle: the sha256 of every file that it read (the public headers, the internal headers, every
module, `CMakeLists.txt` with the active `AIM_MODULE_RELPATHS`, `LICENSE`, and the generator itself) and of the two files that it wrote. The bundle is stale when the digest of any input differs
from the stamp, when an input is missing, when a public header exists that the stamp does not list, or when `aim.h` or `aim.c` is not what the
generator wrote; the check reads files and does not trust modification times, so a touched source does not make a bundle stale and an
edited one does. The message names the files and the cure, to rebuild the
target `aim_hosted_bundle`. `--check` makes the check alone; `--verify` compares a vendored directory with its manifest, version macros,
and the default integer-width declaration in `aim.h`, and exits 2 on any difference. The `aim_int_model` is the default compiled into the
hosted header; host compiler macro overrides are a separate effective build setting. A failed staging or publication leaves no manifest that
can certify a partial file set. Git commit and tree-state provenance are recorded only when the source directory is itself the checkout root;
an archive nested in another worktree is recorded as `unknown`. `--build-dir` defaults to `AIM_BUILD_DIR`, then to `build-dev` or `build` below the
tree that holds the script; `--source-dir` defaults to the tree that the build was configured from (its `CMakeCache.txt`).

Rules for a host:

- Vendor from the aim build of the tag that the qualification names, commit the four files as one commit of the host's `aim-<host>` branch, and put
  the tag and the digests of the manifest in its message. A host that keeps its own banner or character set in the copy (OpenMolcas keeps ASCII
  and a license banner) makes that edit in a later commit; `--verify` then reports the edit, and the qualification record states it.
- Compile `aim.c` as the section "Floating-point requirement" says: no fast-math option, `-ffp-contract=off` on GCC and clang, and on icx
  `-fp-model=precise` (`/fp:precise` on Windows): icx's default model is fast, and `aim.h` stops the compile with an `#error` that says so. The same copy builds the host's in-process bridge and, for a Fortran host, the `ISO_C_BINDING` interfaces: after a re-vendoring, check them
  against `docs/migration-0.0.1-to-0.0.2.md`, since no compiler checks an argument list across languages.
- A host that compiles `aim.c` where a part of the system layer is missing defines `AIM_DISABLE_PTHREADS` (no OS threads: every
  context is serial, except one with the host's own executor), `AIM_DISABLE_DLOPEN` (no loading of shared objects) or
  `AIM_DISABLE_POSIX` (no `<unistd.h>`, no `<sys/stat.h>`, no POSIX feature macros; it implies the other two) for that file.
  CONVENTIONS.md, Section 1.6, says what each removes; the bundle is the same file in every case.
- The staging script of the aim tooling (`tools/build_and_test_qc_host.sh`) vendors for PyBERTHA and BAGEL through the same script, so that a host that is
  staged for a test gets the same four files and the same staleness check as one that is committed; the digests of the manifest go into the
  qualification record. For ChronusQ, openLOWDIN, PySCF and MADNESS it points the host's build at the `hosted` directory of the aim build
  (`AIM_AMALGAMATION_DIR`) and copies nothing; it makes the same staleness check first (`--check`), and refuses a build whose bundle
  carries no stamp, that is any aim build older than the script. The committed branch of such a host still vendors with the script.
- The CMake target `sync_hosted_library` of the aim build calls this script for the five original sibling checkouts (DIRAC, Dalton, OpenMolcas, PySCF, CP2K);
  it writes into those checkouts, so it runs only when the maintainer has asked for the sync. It replaces the copy step of the 2026-12-05 sync notes below.

## Floating-point requirement

aim needs IEEE 754 floating point evaluated as written (CONVENTIONS.md 1.5): its `isfinite()` guards, the `NaN` that marks a value that was not computed,
its error bounds and the identity of bits between derivative orders fail under a fast-math model. What a host build must do:

| For | Do | Never |
| --- | --- | --- |
| `aim.c` and the bridge that includes `aim.h` | GCC and clang: `-ffp-contract=off`; clang-cl: `/fp:precise` and `/clang:-ffp-contract=off`; icx: `-fp-model=precise -ffp-contract=off -Wno-overriding-option` in that order on Linux (`/fp:precise` on Windows, with `/clang:-ffp-contract=off` under `/arch:AVX2`), required; MSVC: `/fp:precise`, the default | `-ffast-math`, `-Ofast`, `-ffinite-math-only`, `/fp:fast`, and icx without `/fp:precise` or `-fp-model=precise` (its default is fast): the header stops the compile with `#error`; `-funsafe-math-optimizations`, `-fassociative-math`, `-fp-model=fast`, `-ffp-model=fast`: no macro shows them, so the host's build must not pass them |
| the executable or shared library that links aim | link without `-ffast-math` or `-Ofast`: GCC then links `crtfastmath.o`, which sets flush-to-zero and denormals-are-zero for the whole process, whatever flags the objects were compiled with | a host linked with `-Ofast` (a Fortran driver, for one) while aim runs inside it |

The hosted `aim.c` sets the same itself where a compiler lets it (`#pragma STDC FP_CONTRACT OFF` for clang, clang-cl and icx, `#pragma GCC optimize
("fp-contract=off")` for GCC, `#pragma fp_contract(off)` for cl, `#pragma float_control(precise, on)` for icx, behind the flag), so a host that compiles it with `-std=gnu17 -march=native` still
gets values that do not depend on the derivative order; the flags above stay the requirement. A host whose build system adds a fast-math option
to every C file, as some do for Fortran-heavy trees, compiles `aim.c` with a per-file override. The aim CMake build refuses these options in its own flags.

On Win64, WinLibs GCC 16.2.0 crashed during the HeH+ basin run when built with `-mavx2` or `-march=native`: its AVX code stored a 32-byte stack object at an address aligned to 16 bytes. The archived probe ran with `-march=native -mno-avx` and with `-Wa,-muse-unaligned-vector-move`; MSYS2 GCC 15.2.0 did not reproduce the crash on the same path. Until the WinLibs compiler and flags have been requalified, leave AVX disabled in WinLibs GCC host builds. Treat this as a tested compiler/code-generation limitation of that WinLibs configuration, not as a general result for every Windows GCC distribution.

Compiler macros reported for `-ffast-math`: GCC, clang and icx define `__FAST_MATH__` (and `__FINITE_MATH_ONLY__` 1, except icx); MSVC and clang for Windows define
`_M_FP_FAST` (`/fp:fast`, also clang's `-ffp-model=fast` and `-funsafe-math-optimizations`). The table in `tests/data/fp_model_table.txt` has the macros of
every measured mode. icx's default model is fast and defines `__NO_MATH_ERRNO__` (and `_M_FP_FAST` on Windows) without `__FAST_MATH__`; none of its
precise models does (`-fp-model=precise`, `strict` and `consistent`; `/fp:precise` and `/fp:strict`). The header refuses icx for either macro, so a build with icx that
says nothing about the model, or says `-fp-model=fast`, `/fp:fast` or `-fno-math-errno`, stops at the header. The aim CMake build passes the flag to every target. icx
under `-fp-model=precise` ignores `-ffinite-math-only`, and `-ffast-math` or `-fp-model=fast=2` after it is refused. On Linux the order of the contraction flag
matters (measured with icx 2026.0, `-O2 -march=native`): `-fp-model=precise` alone leaves `a * b + c` contracted, `-ffp-contract=off` before the model flag is silently
overridden by it, and after it the driver warns that it overrides the model, which `-Werror` makes an error: `-fp-model=precise -ffp-contract=off -Wno-overriding-option`
gives the precise model with no contraction (no fused instruction in the probe). clang-cl and icx contract `a * b + c` by default with
`/arch:AVX2` (`_M_FP_CONTRACT`): pass `/clang:-ffp-contract=off` (icx also `/Qfma-`), because the pragma does not hold against an explicit `-ffp-contract=fast`.

## The CLI and result contract

What a host runner (a campaign script, a CI job, a CTest wrapper) may rely on in 0.0.2. Three results are kept apart: the library
status code of a function, the exit status of the `aim` process, and the documents the process writes. `tests/test_cli_contract.c`
(CTest `c_cli_contract`) pins the numeric values, the exit statuses, the `--iqa` refusal, the audit status token and the keys of the
run summary; the rules for each term of a host's energy manifest are in CONVENTIONS.md 4.4 (item 5).

### Library status codes (`enum aim_status`, `include/aim/export.h`)

A function returns `AIM_OK` or a negative code. Any other negative value, and `-7`, which is not assigned and never returned, is a failure.

| Code | Name | Meaning | A host runner |
| --- | --- | --- | --- |
| 0 | `AIM_OK` | done | continues |
| -1 | `AIM_ERR_ARG` | a null or inconsistent argument; nothing written | fixes the caller |
| -2 | `AIM_ERR_NOMEM` | an allocation failed | stops the unit |
| -3 | `AIM_ERR_RANGE` | a count, capacity or value is outside its range (a capacity too small for the result; two charged centres at one point) | enlarges the buffer or refuses the input |
| -4 | `AIM_ERR_IO` | a file cannot be opened, written or replaced | stops the unit |
| -5 | `AIM_ERR_PARSE` | the file is malformed or incomplete (a count that does not match its block, a missing `<End of WFX File>`, an electron count that differs from `<Number of Electrons>` by more than 1e-3, a manifest that violates its limits) | records the export as defective; it is not a bug of the analysis |
| -6 | `AIM_ERR_CONVERGE` | the work finished without meeting its tolerance, or a result it needs is not usable. The functions that document it (`aim_integrate_basins*`, `aim_integrate_density_basins*`, `aim_h5_run_project*`) have written every output | keeps the output as uncertified; reads `aim_basin_report.converged` per basin; never reports it as converged |
| -7 | (unassigned) | never returned | treats it as a failure |
| -8 | `AIM_ERR_UNSUPPORTED` | the data cannot be represented, or do not determine the requested quantity (basin interaction energies on a handle with no pair density, an energy of an operator aim does not evaluate, a four-component file given to the scalar loader, a build without HDF5) | records the observable as unavailable or unresolved, with the reason; does not substitute another quantity |
| -9 | `AIM_ERR_PRECISION` | a derivative may have lost more than half its digits (`aim_eval_density_jet`); every output is written | reads `imprecise_out` |
| -10 | `AIM_ERR_LEGACY_WALLED` | a literature-comparison function was called without the build option and the opt-in argument | stops; the canonical call is `aim_integrate_*` with `compute_bie` |

**The detail of a failure.** `aim_last_error_detail()` (`include/aim/export.h`) returns, on the calling thread, a sentence that names what a parser or
converter refused (the section, the line and the reason), and the empty string after a call that succeeded; read it right after the call that failed, since the
next call that sets it replaces it. `aim convert`, `aim run`, `aim verify` and the loaders print it under their `ERROR` line, for example
`native energy terms: line 4 "one_electron -5.6x": the value of "one_electron" is not a finite number`; a runner that keeps stderr keeps both lines.

### Exit status of `aim`

| Status | Meaning |
| --- | --- |
| 0 | the command did what was asked. For `aim run`, a library status of -6 (a basin not converged) is still 0: the container is written, the `FILE` line says `run_rc=-6`, and the summary's `status` is `completed_with_warning` (`completed` with `run_rc` 0 otherwise). A host reads `status` and the audit; the exit status alone does not say that a run converged. For `aim verify --audit` the exit status is 0 for `status=passed` and `status=partial`. |
| 1 | the command ran and failed: an input that cannot be read or is not what the command needs, a computation that did not finish (any `aim run` status other than 0, -6 and the refusal of status 2), a refusal to overwrite a file that is not an AIM container, `aim verify --audit` with `status=failed`, `aim verify --qc-energy` that is not `qc_energy=passed` (failed or unresolved). |
| 2 | usage: an unknown subcommand or option, a missing or ill-formed argument, a request refused before any work (`--selector` with an unavailable field, `--legacy` in a build without it, `--qc-energy` on a WFX or JSON target), the pre-0.0.2 flags `--iqa`, `--no-iqa` and `--iqa-curvature` of any subcommand, and `aim run` of a density that has no isolated attractor (a continuum of maxima, as the shell about a cage at the nucleus of a one-electron ion in a p-only basis): library status -8, the critical-point graph is written, the terminal says `REFUSED [code]: reason`, the summary's `status` is `refused`, and no basin table is written (CONVENTIONS.md, K3). The `--iqa` flags print `ERROR: --iqa was renamed in 0.0.2: use --bie ...` and write nothing. |

No other status is used. A signal or a crash is the host's to detect.

### Inputs that are refused

0.0.2 refuses inputs that earlier versions read as another input: a bundle argument that is not a mode (usage error, exit status 2, nothing written),
an AIM-H5 `/geometry/atomic_numbers` that is not an element number (`AIM_ERR_PARSE`), a `.wfn` whose lines disagree with its counts (`AIM_ERR_PARSE`) and an
RDM tensor block whose extents exceed what it can hold (`AIM_ERR_RANGE`). A runner that treated a zero status on such an input as a result must now expect the
refusal and no output file. `docs/migration-0.0.1-to-0.0.2.md`, section 6.1, lists them; the list is finalised at integration.

### Environment read by the CLI

| Variable or file | Effect |
| --- | --- |
| `AIM_CPUS` | the default worker count; `--cpus`, `--threads` and `-j` override it |
| `AIM_SCRATCH_DIR` | where `aim verify` imports a WFX or JSON input: a private directory (mode 0700, `aim-scratch.<pid>.<n>`) below it, else below the system temporary directory (`TMPDIR`; `TEMP` or `TMP` on Windows), else below the working directory; the directory and its file are removed when the command ends. Nothing is written beside the input, which may be read-only. When no scratch directory can be made, the command exits 1 and names `AIM_SCRATCH_DIR` |
| `~/.config/<AIM_CLI_NAME>/config.toml` | a `[parameters]` table of `aim params` keys, applied to every CLI run: a runner whose results must not depend on a user's file sets `HOME` to a directory without one |

Other temporaries of the CLI (`aim run`, `aim convert`, the JSON writers) are siblings of the output that the caller named, not of an input.

### `aim verify --audit`

One line per molecule (a multi-molecule project is audited molecule by molecule, and the exit status is 1 when any is `failed`). The line
starts with two blanks and `AUDIT <label>`, then `key=value` tokens separated by single blanks (no blank inside a value), and always ends
with `status=<passed|partial|failed>` and a newline. The tokens a runner needs:

| Token | Values |
| --- | --- |
| `domain=` | `molecular`, `spinor` or `periodic` |
| `electrons=`, `dN=`, `tol_N=` | the independent electron count, the regional sum minus it, and the tolerance (electrons) |
| `state_converged=`, `state_solved=` | `1` or `0` from the identity record of the selected state (`unavailable` when the file has none); `state_solved=` is printed only for a state the host did not solve. `state_converged=0` adds `state_not_converged` to `unresolved=` (`state_not_solved` likewise): the audit is `partial`, never `passed` |
| `chi=`, `cp_flags=`, `unconverged=` | Euler characteristic of the critical points, search flags, number of unconverged basins (`unavailable` when no integration evidence was stored) |
| `sum_L=`, `tol_L=`, `max_basin_K_minus_G_minus_L=` | Laplacian closure over the basins and the per-basin kinetic identity (hartree) |
| `bie_status=`, `bie_reason=` | the stored BIE route outcome and its reason; an unavailable or unresolved route contributes to `unresolved=` and is never interpreted as a component-sum result. A recorded `convergence_unresolved` is an audit failure even if individual panel counters are zero, because global closure can remain unresolved. |
| `energy_closure=` | `passed`, `failed`, `unresolved`, `unavailable` (no basin energies to close on) or `unverified`; with `energy_operator=`, `E_ref=`, `dE=`, `tol_E=` (hartree) |
| `field_partition=`, `field_energy_closure=` | `punctured_maxwell_field` and its independent endpoint/volume closure audit; `field_d<channel>=` and `field_err_<channel>=` report raw residuals and the applicable successive-rule or adaptive radial-plus-angular diagnostics, `kinetic=signed_rest_subtracted_Dirac`, `K2=open` and `J0_selector_M1=open` retain the open conditions. A token-only import has `field_diagnostics=unavailable` and a partial audit. |
| `native_terms=` | `passed`, `unresolved` or `failed`: the term-by-term comparison with the host's `<AIM Native Energy Terms>`; `native_terms_reason=` names why nothing or not everything was compared; `native_terms_unevaluated=` lists the host terms aim did not compare; `native_terms_approximation=` the declared two-electron approximation; `dE_<term>=` the residuals (hartree) |
| `x2c_decoupling=`, `x2c_global_picture_change=`, `x2c_spin_orbit_screening=`, `x2c_nuclear_model=`, `x2c_two_electron_picture_change=` | present only when the file carries `<AIM One-Electron Operator>` (CONVENTIONS.md 4.11.15): what the host's X2C SCF used, which its `2C-X2C` label does not say. The one-electron term is then unresolved (`native_terms_reason=host_one_electron_operator_x2c_not_evaluated`, also from the label alone, without these tokens), is never compared with a Dirac one-electron energy, and the repulsion of the nuclei is still compared; the stored `bie_reason=` is `x2c_operator_not_partitionable` (no regional energies of the operator; the topology and the populations are unchanged) |
| `pair_density=`, `pair_density_reason=` | `unavailable` and its reason when the state has no pair density to integrate, among them a one-electron state with a functional, a pseudopotential or an ECP (`exchange_correlation_functional`, `pseudopotential`, `effective_core_potential`, `declared_by_host`; CONVENTIONS.md 4.11.11); with it `energy_closure=unavailable` |
| `cc_pair=`, `cc_pair_kind=`, `cc_pair_orbitals=`, `cc_pair_spin_summed=`, `cc_pair_antihermitian_max=`, `cc_pair_antihermitian_fro=`, `cc_pair_hermitian_residual=`, `cc_pair_hermitian_check=`, `cc_pair_n_representability=` | present for a state of a coupled-cluster kind that has a pair record (1.1.1): `cc_pair=hermitian_part_of_raw` (`hermitian_part_raw_not_archived` when the host archived no raw record), the kind, the extent of the pair's axes and whether they are spatial orbitals (1) or spinors (0), the largest element and the Frobenius norm of $(P-P^\dagger)/2$ measured on the raw record, the largest difference of the stored block from $(P+P^\dagger)/2$ of the raw record and `cc_pair_hermitian_check=passed` when it is below $10^{-8}$ (`failed` is an audit failure: the stored block is not the Hermitian part of the raw one), and `cc_pair_n_representability=not_required`: aim neither requires nor tests that the pair is N-representable or positive. Read from the archive of the file, so on the spinor route as well |
| `cc_pair=unavailable`, `cc_pair_kind=`, `cc_pair_status=`, `cc_pair_reason=` | a state of a coupled-cluster kind whose host wrote no pair: the status of its rank-two coverage entry (`UNAVAILABLE`, `NOT_EXPORTED`, `absent`) and the code its reason opens with when it has one (`cc_pair_density_too_large`, `cc_pair_density_unsupported`, `eom_cc_pair_density_unsupported`, `cc_pair_self_check_failed`, `cc_pair_export_check_failed`, `cc_pair_density_not_formed`); a reason without a code is not turned into one |
| `empty_basin_energy=` | the number of basins without population that carry energy (K3: a basin that holds no electron holds no energy); any is `status=failed` |
| `external_charges=`, `external_charge_self_energy=` | the number of external point charges and the repulsion among them that the host's Hamiltonian omits (hartree, signed) |
| `route=`, `route_status=`, `release=`, `blockers=` | present only for a density-grid result (the periodic cell, route `periodic_scalar`, or the isolated box, `uniform_grid_scalar`): the route of the run, its status `experimental`, the release that says so (`0.0.2`) and the blockers that keep it so (`B18,B19` or `B19`); with them the reason is `experimental_grid_route` (section "Experimental density-grid routes") |
| `unresolved=` | the comma-separated list of every item that was neither confirmed nor refuted |
| `status=` | see below |

| `status=` | Meaning | Exit |
| --- | --- | --- |
| `passed` | every check that was made passed, and nothing is unresolved or unavailable | 0 |
| `partial` | nothing failed, but at least one item is unresolved or unavailable; each is named in `unresolved=` (an absent manifest, a host term aim does not evaluate such as `exchange_correlation`, `dkh_one_electron_correction` or `ecp`, a one-electron operator aim does not evaluate, a declared two-electron approximation, no basin energy to close on, a multicomponent state: `multicomponent_operator_not_consumed`, an experimental density-grid route: `experimental_grid_route`, a state its host did not converge or solve: `state_not_converged`, `state_not_solved`; a pair density that is unavailable is named by `pair_density_reason=`) | 0 |
| `failed` | any residual above its tolerance, any inconsistent topology or population, a basin without population that carries energy (`empty_basin_energy=`), a `df_only` (non-research, cartoon) container that carries no route record (`reason=non_research_df_only`) | 1 |

A campaign marks a molecule `completed` only when the audit reconciles every manifest term or names the unresolved ones: `passed` is the
first case, `partial` the second, and the names after `unresolved=` go into the qualification record (section "Qualification receipt
template"). `partial` is never reported as `passed`. Regional closure against aim's own molecular value cannot see an omitted term, so
the term comparison is the check that can. `aim verify --qc-energy <operator> <native_Ha> <tol_mol> <tol_reg> <tol_end> <file>` adds
` qc_energy=passed|failed|unresolved` with the three signed residuals `dE_mol_native=`, `dE_reg_mol=`, `dE_reg_native=`; only `passed`
exits 0: an `unresolved` comparison carries `reason=` (an operator that does not match, a state that is not selected and converged, a
declared approximation, no regional energy, a multicomponent state: `multicomponent_operator_not_consumed`) and also ends the line with `status=failed`.

A state with quantum species (a `<Non-BO Quantum Species>` block, `/multicomponent/n_species`) has a host total that contains the species' own terms and their coupling with the electrons, which aim's electronic energies do not (`aim_h5_read_species_count` reads the number; `AIM_ERR_UNSUPPORTED` for an electronic-only state). The audit compares no term with it: `native_terms=unresolved native_terms_reason=multicomponent_operator_not_consumed`, `unresolved=multicomponent_operator_not_consumed`, `status=partial`, whatever the manifest says; `--qc-energy` ends `qc_energy=unresolved ... reason=multicomponent_operator_not_consumed` and prints no residual. The closure of the electronic basin sum against the electronic molecular energy, which compares like with like, is unchanged. The reason gives way to a comparison when aim consumes the multicomponent operator (planned for a later release).

Two more lines follow the molecule line of each molecule, each starting with two blanks: `THEORY_CELL corner=... picture=...
terms=... species=... pair_density=... time=... method=... unrecorded=... partition=... bie=... producer=...` and
`THEORY_CHAIN nuclei=... c=... picture=... ops=... twoe=... qed=... pair=... time=... basis=...` (CONVENTIONS.md 4.13). They label the state
from its records, say `unrecorded` where the export is silent, and change neither `status=` nor the exit status. `aim inspect` prints the
same two lines after its own, for a WFX, a JSON file or an AIM-H5 container, whether or not the wavefunction itself loads.

### Experimental density-grid routes

In 0.0.2 the two density-grid routes, the periodic cell (`/periodic/rho_grid`, route `periodic_scalar`) and the isolated box (`/fields/uniform_grid`, route `uniform_grid_scalar`), are experimental (blockers B18, periodic only, and B19; CONVENTIONS.md, Principle 1, says what each is, what a run measures and what it does not evaluate). Every run says so where a host reads it, and a runner that sees `route_status` `experimental` records the populations, charges and energies of the run as unqualified, with the blockers named, and never as `passed`.

| Where | What |
| --- | --- |
| AIM-H5 | `/aim/route` (`route`, `status` = `experimental`, `release` = `0.0.2`, `blockers`, `b18`, `b19`, `unmet`, `summary`, `nuclear_*`, `grid_minus_count`), written on every exit that leaves results, and `/aim/basins/route_status` next to the populations. `aim_h5_read_grid_route` reads the record; `AIM_ERR_UNSUPPORTED` when the file has none (a run before 0.0.2, or no grid route, or a build without HDF5) |
| stderr of `aim run` | `NOTICE [EXPERIMENTAL ROUTE]: <summary>`, before the summary is collected, so that a run without basins says it too; it replaces the `CARTOON MODE` notice, because these routes use no Gaussian density fit |
| stdout of `aim run`, `verify`, `inspect`, `bundle` | one line after the `MOL` line that starts with two blanks and `ROUTE`, then the label, a bar and the summary; a periodic result written before the record existed gets it too (experimental all the same) |
| `aim run --json` | the object `grid_route`: `route`, `status`, `release`, `blockers`, `b18`, `b19`, `recorded` (0 for a result written before the record existed), `unmet`, `nuclear_evaluated`, `nuclear_atom`, `nuclear_relative_max`, `nuclear_absolute_max`, `grid_minus_count`, `summary`; absent for every other run |
| container JSON (`aim convert <file> <name>.json`, `aim_json_export_file`) | the same object as top-level `grid_route` (without `recorded`), and `route_status` and `route_blockers` in `basins` |
| `aim verify --audit` | `route=`, `route_status=`, `release=`, `blockers=`, `reason=experimental_grid_route` and `unresolved=experimental_grid_route`, with `status=partial` and exit 0 after the checks it can make (topology, populations against the producer's electron count): never `passed`, and not `failed` for being experimental. A population that misses the producer's count, or an inconsistent topology, is a mismatch and still ends in `status=failed` (exit 1). The isolated box has no reader of its electron count in the audit (`domain=uniform_grid reference=unavailable`, listed as `reference_electron_count`), so its closure is unresolved |

The library status codes, the `/aim/status` vocabulary and the exit statuses of every other command are unchanged: a periodic cell returns -6 (`AIM_ERR_CONVERGE`, B18; `aim run` exits 0 with `status=completed_with_warning`) and the isolated box returns 0. A container that is merely `df_only` has no route record and keeps `reason=non_research_df_only` with `status=failed`.

### Result documents

Three documents are not the same thing and none replaces another.

**1. `aim.result.v1`, the result envelope.** The strict schema is `schemas/aim-result-v1.schema.json` (JSON Schema 2020-12;
`additionalProperties` is false at every level). In 0.0.2 aim does not write this envelope (`aim run` writes no `/aim/result_v1`: the flag
`has_result_v1` is absent or 0); the host's receipt tooling assembles it from the run and checks it against the schema, binding the
input, the AIM-H5 container and the aim bundle by digest.

| Field | Type | Required | Content |
| --- | --- | --- | --- |
| `schema` | the string `"aim.result.v1"` | yes | |
| `created_utc` | string, RFC 3339 date-time | no | when the envelope was made, UTC |
| `provenance.input_sha256` | 64 lowercase hexadecimal digits | yes | digest of the input state file |
| `provenance.input_uri` | non-empty string | no | its name or URI |
| `provenance.producer.name`, `.version` | non-empty strings | yes | the program that produced the numbers |
| `provenance.producer.source_sha256` | 64 hex digits | no | digest of the producer's source (for aim: `aim.c` of the bundle) |
| `selection.field`, `selection.selector` | non-empty strings | yes | the field analysed and the selector that partitioned space |
| `selection.frame.id` (`.description`) | non-empty string (string) | yes (no) | the frame or slice of the field, `none` when there is none |
| `selection.units` | object with at least one property; each value a non-empty string | yes | the unit of each class of quantity used, e.g. `"energy": "hartree"`, `"population": "electron"`, `"length": "bohr"` |
| `quantities` | object with at least one property; names match `^[A-Za-z][A-Za-z0-9_.-]*$` | yes | one entry per quantity, below |
| `arrays` | object (may be empty); the same names | yes | one entry per array, below |
| `metadata` | object | no | anything else; not interpreted |

A quantity is one of three objects, each with `unit` (non-empty string) and optional `description`:
`{"status": "available", "value": <number>}`; `{"status": "available", "array": "<name of an entry of arrays>"}`; or
`{"status": "unavailable" | "not_computed" | "not_applicable" | "indeterminate", "value": null, "reason": "<non-empty>"}`. A quantity that is not
available is never a number: it carries `null` and the reason. An array is `{"dtype": "float64", "shape": [<1 to 8 non-negative integers>],
"order": "row-major", "unit": <string>, "sha256": <64 hex digits>, ...}` with exactly one of `"data": [<numbers>]` or
`"storage": {"format": "hdf5", "file": "<name>.aimh5", "dataset": "/aim/arrays/<name>"}` (a sibling AIM-H5 file and the `/aim/arrays` group of
CONVENTIONS.md 4.8; the schema of 0.0.1 required `<name>.h5` and `/arrays/<name>`, see `docs/migration-0.0.1-to-0.0.2.md`). The digest is of the array's IEEE binary64
little-endian bytes in row-major order (the receipts use that definition; the schema checks only its form). Every
number is finite: a value that cannot be represented is `unavailable`, not `NaN` or `Infinity`, which JSON does not have.

**2. The run summary of `aim run --json <file>`.** It has no `schema` key and is not the envelope. One object, written atomically; a
number that is not finite is `null`. Units: electrons, hartree, bohr, seconds.

| Key | Type | Content |
| --- | --- | --- |
| `engine_version` | string | `AIM_VERSION_STRING` of the library |
| `status` | `"completed"`, `"completed_with_warning"` or `"refused"` | the second when `run_rc` is not 0 or a basin is unconverged; the third for a density with no isolated attractor (exit status 2), with the object `refusal` (`code`, `reason`, `degenerate_points`), `n_basins` 0 and `has_bie`, `is_4c` null |
| `run_rc` | integer | the library status of the run: 0, or -6 (written, not certified) |
| `bie_requested`, `ints_requested`, `ints_effective` | integers | `--bie` mode (0 off, 1 on, 2 auto), `--ints` (-1 auto, 0, 1, 2) and the level actually populated |
| `in_wfx`, `in_h5`, `out_h5`, `out_wfx` | string or `null` | the paths of the run (`out_h5` is `null` when only a WFX was asked) |
| `selector` | object | `requested`, `effective`, `descriptor`, `transform`, `frame`, `representation`, `tier`, `best_case_tier`, `marks_met`, `rho_alias_to_J0_space`, `marks` (`M1` to `M5`) |
| `diagnostics_requested`, `diagnostics_h5_group` | unsigned integer, string or `null` | bit set of `--diagnostic`; `/aim/diagnostics` when requested |
| `libver` | two integers | HDF5 format bounds of the container |
| `n_cps`, `counts_nbrc`, `euler` | integer, four integers, integer | critical points, their numbers `[n, b, r, c]` and `n - b + r - c` |
| `n_atoms`, `n_unconverged_basins` | integers | rows of the basin table (one per nucleus and per non-nuclear attractor), and the basins that did not converge |
| `n_basins`, `multinuclear_basins`, `unassigned_nuclei` | integer, array, array | K3: the rows that are basins (a nucleus without an attractor of its own lies inside another basin and is not one); the basins that hold several nuclei (`basin`, `name`, `nuclei`, `nuclear_charge`, `N`, `q`; 1-based); the nuclei on a zero-flux surface, reported and not assigned |
| `sum_N`, `sum_L`, `sum_G`, `sum_K` | numbers | electrons in all basins; the sums of `L = K - G`, `G`, `K` (hartree) |
| `has_bie`, `is_4c`, `sum_E_BIE` | integer, integer, number | basin interaction energies present, four-component, their sum (hartree) |
| `bie_status`, `bie_reason` | strings | the requested BIE route outcome and its reason: `available`, `unavailable`, `unsupported`, `convergence_unresolved` or `not_requested`; old files with stored BIE energies infer `available`, while old no-BIE files have no record. Optional WFX `<AIM Results Summary>` fields preserve a recorded outcome across WFX round-trips. |
| `native_status`, `native_operator`, `native_reason`, `sum_E_native`, `ref_E_native`, `host_native_total`, `native_minus_host`, `native_state_matches`, `native_terms`, `native_unevaluated` | | present only for a four-component file with a native host operator record: `native_terms` maps `one_electron`, `nuclear_repulsion`, `two_electron`, `small_small_model` to `{aim, host, residual}` (hartree) |
| `n_external_charges`, `external_charge_self_energy` | integer, number | present only when external point charges exist (hartree, signed) |
| `grid_route` | object | present only for a density-grid result: the route record of the previous section (`route`, `status`, `release`, `blockers`, `b18`, `b19`, `recorded`, `unmet`, `nuclear_*`, `grid_minus_count`, `summary`) |
| `n_traced_paths`, `n_path_points`, `has_approx_density`, `has_integrals` | integers | |
| `eval_mode`, `research_grade` | `"exact"`, `"df_polish"` or `"df_only"`; 1 or 0 | a `df_only` container is not research grade and fails `--audit` (`non_research_df_only`); a density-grid route writes `research_grade` 0, in `/aim` and in its report group, because it is experimental (`grid_route`) |
| `scale_factor`, `density_cutoff`, `population_tolerance`, `density_cutoff_override`, `population_tolerance_override` | numbers, integers | the effective settings (density in electrons per bohr cubed, population in electrons) |
| `df_options` | object or `null` | the density-fitting construction options when a fit is stored |
| `wall_sec` | number | wall time of the analysis |

**3. The MCP run receipt `aim.mcp.run-receipt.v1`,** written beside the container by the `aim_run` tool of `aim mcp`: `schema`, `run_status`
(`completed` or `completed_with_warning`), `scientific_status` (`passed`, `failed` or `unresolved`), `reservation_id`, `input`
(`path`, `file_path`, `sha256`), `output` (`aimh5_path`, `aimh5_sha256`, `receipt_path`), `state` (the state identity), `settings`,
`topology`, `basin_integration`, `population_closure`, `bie`, `native_reference`, `aim_molecular`, `energy_closure` (the three
residuals, each with `residual_hartree`, `tolerance_hartree`, `numeric_status` and `qualification_status`) and `engine.version`.
`scientific_status` is `passed` only when the state is selected, solved and converged, the native operator is declared as
`nonrelativistic_coulomb`, all three residuals are within the tolerances given in the call, the population closes, and the basin
integration is converged with its errors recorded; it is `failed` when a residual or the population is outside its tolerance, and
`unresolved` otherwise.

## Qualification receipt template

A host's qualification is one document, `QUALIFICATION.md` in the host's `aim-<host>` branch, and the receipts
it cites. This section says what the document must contain; a host copies the skeleton below and fills every field, or states why a field
does not apply. It uses the evidence tags **[M]** measured by a command whose output is a file named here, **[C]** read from code at the
file and line cited, and **[P]** pending (a run that has not been made). A statement without a tag is not evidence. Nothing in a receipt is
copied from another run: a number that is cited comes from a file whose digest the receipt records.

### 1. Header, binaries and conditions

| Field | Content |
| --- | --- |
| Host | name, repository, branch `aim-<host>`, HEAD commit, upstream base commit and the number of commits above it |
| aim | the tag and commit of the aim release the host ran against, `aim --version`, sha256 of the CLI, `AIM_VERSION_STRING` of the bundle |
| Hosted bundle | sha256 of the vendored `aim.h` and `aim.c` and of `aim.LICENSE`, the `aim.manifest` of the host tree, and whether the digests equal those of the aim build under test (`tools/vendor_hosted_aim.sh --verify`) |
| Host build | build directory, generator, build type, compiler and version, BLAS and integer model, options that enable the bridge, sha256 of the executable under test |
| Binaries | one row per binary that carries results (a regression suite may run on one build while a fix is built in another): name, file, source commit, sha256, the results taken with it; and the baseline build before the host's aim commits |
| Conditions | threads and scheduling of the host and of aim, whether a shared lock was held, pauses, and which results ran under which conditions; a test that fails under a restricted scheduling is rerun at normal priority on the same binary before it is called a failure |

### 2. State of the qualification

One table with a row for each deliverable (exporter honesty, energy-term manifest, approximation record, refusals, the seven acceptance
items, the six silent-failure classes, the per-observable verdicts, the upstream suite, the zoo campaign, the receipts, the size ladder,
the direct route) and its state: done, pending [P], or open with the item number of section 8.

### 3. Acceptance items 1 to 7

Answer each item of "Acceptance for an electronic state exported to AIM" above, in order, with its evidence and one of **Met**, **Partly met**
or **Open**:

1. native density dataset, basis and orbital ordering; 2. the reconstructed field against the native one (the tolerance stated before the run,
the matrix-level checks, and the density at off-nucleus points on every export path, refusing to write on failure, with the points and the
tolerances); 3. the RDM hierarchy as a table, one row per rank and species sector, labelled `exact full`, `exact with explicit reconstruction`,
`active-space only`, `model-derived` or `unavailable`, with the label that the file carries; 4. container and digest binding: solver
checkpoint, state identity, exported field, aim library and raw evidence by digest; 5. a successful run is not proof: what the exporter does
when the density is absent or unverifiable; 6. each observable against the RDM sectors it uses, and whether aim evaluated an instantaneous 3D
field, a stationary ridge, a time-dependent 4D event or a joint density; 7. the three signed residuals with their tolerances fixed beforehand:

| State | native E (hartree) | AIM molecular minus native | regional minus molecular | regional minus native | per term: one-electron, nuclear, two-electron | verdict |
| --- | --- | --- | --- | --- | --- | --- |

with the reference precision of the native number and the integration evidence (`unconverged=`, the per-basin errors). Agreement through
cancellation, a native number copied into an aim result, or a regional sum normalized to a target does not qualify.

### 4. The six silent-failure classes

For every class of "Silent-failure classes in host exports" above, in order (operator label against the operator solved; native total with
terms no record names; approximated integrals not declared; state mislabelled or convergence asserted; exported density not the native
density; format defects), a row: does the class apply to this host; the record or check the host writes; the evidence (a test, a receipt,
a commit); the verdict (met, partly met, open). A class that does not apply says why.

### 5. Verdicts per observable

One row for each method the host exports and one column for each observable, each cell **Q** qualified, **U** unresolved (reason in a lettered
note), **N** unavailable (reason) or **P** pending:

| Method | topology | N | L, G, K | point density | multipoles | BIE | molecular energy | per-term native reconciliation |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |

Rows to include where the host has them: the closed-shell and open-shell references, Kohn-Sham states, a declared density fitting or other
approximation, a dispersion or embedding term, point charges, the direct route (in-process bridge) against the file route, and each correlated
method. A Kohn-Sham or approximated state is **U** or **N** in the energy columns with the terms named, never **Q**.

### 6. Evidence

**6.1 Routes.** The file route and the direct route on the same state: the largest difference of a population and of each regional quantity.
**6.2 Defects found in the host while qualifying**, with the commit that fixed each. **6.3 The host's own regression suite**, on the binary named
in section 1, one row per test:

| Test | Set | Result | Seconds | Scheduling | First run | Baseline build | Rerun | Note |
| --- | --- | --- | ---: | --- | --- | --- | --- | --- |

Result is **passed**, **failed-preexisting** (it fails on the baseline build too, at the same place; the note names the place), **failed-regression**
(it passes on the baseline and fails now) or **not run**; every failure is rerun on the baseline before it is classified, and a regression is a
blocker. The table is generated from the suite's own results file, never typed. **6.4 The test-molecule (zoo) campaign** run with
`--stop-on-problem`, one row per molecule:

| Molecule | Method | Export | `native_terms` | `status` | `unresolved=` | Problem and its disposition |
| --- | --- | --- | --- | --- | --- | --- |

A molecule is `completed` only when `aim verify --audit` ends in `status=passed`, or in `status=partial` with every name after `unresolved=`
accounted for in section 5; a `failed` stops the campaign and is diagnosed before the next case. **6.5 Acceptance receipts**, below. **6.6 The size
ladder:** water and the all-trans n-alkanes in the same deck, per member the host's wall time and peak memory, the export sizes, aim's load
time and peak memory, the run time, `sum_N` and its residual, whether basin interaction energies were formed, and the residuals of the audit;
the first member that fails, and why.

### 7. Receipts

One receipt per unit, a unit being a canary through one route or one refusal. A command reruns every unit from an aim build and a host build
and writes, below one directory per unit, the inputs, the host's output, the WFX and AIM-H5 files, the logs of every aim command, the audit
and the energy comparison as text, `aim.result.v1.json` (the envelope of `schemas/aim-result-v1.schema.json`, assembled by the host's tooling
and checked against the schema) and `receipt.json`; then `index.json`, `RECEIPTS.md` and `SHA256SUMS` of the whole tree. `receipt.json`:

```
{
  "receipt": "<host>-aim-<version>-unit-v1",
  "canary": "<name>", "route": "wfx" | "direct" | "refusal", "what": "<one line>", "method": "<RHF | UHF | KS-DFT ...>",
  "created_utc": "<RFC 3339>",
  "inputs": { "<file>": { "file": "<name>", "sha256": "<64 hex>" } },
  "input_for_aim_sha256": "<64 hex>",
  "solver_checkpoint": { "file": "<name>" | null, "sha256": "<64 hex>", "bytes": <n> },
  "native": { "energy_hartree": <number>, "kind": "<HF | DFT ...>" },
  "provenance": {
    "host": { "head": "<commit>", "binary_sha256": "<64 hex>", "banner": { ... }, "banner_commit_is_head": <bool> },
    "bundle": { "aim_build_hosted_sha256": { "aim.h": "...", "aim.c": "..." }, "vendored_in_host_sha256": { "aim.h": "...", "aim.c": "..." } },
    "aim_cli": { "version": "<AIM_VERSION_STRING>", "sha256": "<64 hex>" }
  },
  "commands": [ { "argv": [ ... ], "status": <n>, "seconds": <number> } ],
  "files": { "<name>": { "sha256": "<64 hex>", "bytes": <n> } },
  "checks": [ { "name": "...", "value": <number>, "tolerance": <number>, "pass": <bool>, "note": "..." } ],
  "verdict": { "<observable>": { "status": "qualified" | "unresolved" | "unavailable" | "failed", "reason": "..." } },
  "status": "passed" | "partial" | "failed"
}
```

The tolerances in `checks` are constants of the receipt tool, set before the first run, and the unit's `status` is `passed` only when every
verdict is `qualified`, `partial` when none failed, and `failed` otherwise. Each receipt includes a negative control that the host's export or
check refuses (a manifest tampered by 1e-4 must turn `native_terms` into `failed`; an interchanged pair of primitives must be flagged by the
density comparison), and a refusal unit for each system the exporter refuses (point charges, counterpoise, an approximation it cannot declare):
the exit status, the reason, and no file written.

### 8. Open items, not claimed, reproduction

**Open items**: numbered, each with what is missing, who owns it (the host or aim), and the receipt that closes it; the template's section 2 refers
to them by number. **Not claimed**: every state, method, basis class, operator and size the qualification does not cover, stated as a
sentence, with the limits of each comparison (the precision of the native evaluator, the points compared, the functions not covered).
**Reproduction**: the commands, from a clean checkout of the host's `aim-<host>` branch and the aim tag, that rebuild the host with the
vendored bundle, rerun the suite, the campaign, the receipts and the ladder, and regenerate the tables of sections 6.3 to 6.6 from their results
files.

## Historical host sync notes through 2026-12-05

State 2026-12-04: DIRAC, Dalton, OpenMolcas, PySCF carried hosted v1.4.0 (branch ecbrown, clean, level with the
maintainer's remotes); CP2K carries v1.5.0, one local commit not pushed.
Do after fix2 and ints are merged, the version is 1.6.0 and all tests pass:
1. cmake target sync_hosted_library (copies hosted aim.h/aim.c into the hosts).
2. Check each host's bridge against API and behaviour changes (basin integration, IQA, geometry Auto-mode SCF may return NULL,
   new integrals symbols; zero_ode no longer trajectory-free; summit routine outputs NaN for removed terms).
3. OpenMolcas: src/aim_util/AIM.{h,c} must stay 7-bit ASCII with its 10-line LGPL v2.1 banner (verify after copy);
   Dalton, PySCF, DIRAC: keep any host banners the same way.
4. Build each host's AIM bridge and run its AIM tests; say what was not built.
5. Commit locally in each host, signed, no attribution. Push only when the maintainer says so.

## Push authorisation (2026-12-04)

Asked "Push the updated DIRAC, Dalton, OpenMolcas, PySCF and CP2K copies?", the maintainer answered yes. This covers
pushing branch `ecbrown` to the maintainer's own fork remotes (`github`; `gitlab` for DIRAC) after each host is updated,
built and tested. It replaces the earlier "CP2K stays local". Never push to `origin`. Skip and report any host whose
build or tests fail.

## 1.7.0 sync (2026-12-04)

Maintainer: "yes sync them again". After 1.7.0 is released, sync all five hosts as for 1.6.0 (update, build, test, push
branch `ecbrown` to the maintainer's forks only; skip and report any host that fails). Handle the new status codes:
PySCF's refine_cp must not raise on a non-converged refinement without saying why; allow for the slower critical-point
search in test timeouts. Report the 1.6.0 sync's open items first (PySCF long test and the test that already failed).

## 1.6.0 sync result (reported 2026-12-04)

- Pushed, signed: CP2K 0187cfc18f (github), OpenMolcas 2b5f81271 (github), DIRAC f050c35a1 (gitlab; the github fork is
  one commit behind), Dalton d7402df17 (github; aim_aim_iqa3d references updated, closer to exact conditions).
- PySCF: not committed or pushed. Baseline before any change: a stale version assertion (fixed) and
  test_krgasscf_scf_fci_relativistic_and_ecp_edf (density symmetry 1.26e-11 against 1e-12), which fails the same way
  with the new library. Full 4-thread run and a 1-thread rerun were unfinished.
- Slowdown to investigate (loaded machine): CP2K water AIM 14 s (1.5.0) to 913 s; sum E_IQA moved -74.944 to -76.006
  hartree. Dalton B2- 9-21 s to 6-25 min (against 1.4.0).
- Each host gained aim_host_basins.c to report convergence; it duplicates the library symmetry test.
- 2026-12-04, maintainer: "wait for the 1.7.0 sync". PySCF changes stay uncommitted in its working tree until then.
- Later report: the KRGASSCF symmetry test passes single-threaded with 1.6.0 (3790 s) and fails at 4 threads before and
  after, so it depends on thread count (old library not run single-threaded). The first test of the full 4-thread run,
  test_b2_anion_sacasscf_dissociation_benchmark, took 451 s before the update and had not finished after hours.
- 1.7.0 behaviour change: aim_integrate_basins and its _sym/_flat/_tol/_zero_ode variants now return -6 (outputs
  written) when an atom is unconverged; hosts that treat any non-zero status as fatal must handle it.
- Full PySCF run finished: 3 passed, 1 failed (the thread-dependent KRGASSCF symmetry test), 8525 s;
  test_b2_anion_sacasscf_dissociation_benchmark passes but takes 8399 s against 451 s (about 19 times). Not pushed.
- 1.7.0 loader changes (0b769af): aim_wfn_set_active_2rdm rejects non-finite matrices, wrong trace, bad indices or a
  differing electron count. Dalton quits if it fails; DIRAC ignores the return and would then get -8 from IQA. DIRAC's
  in-memory four-component path may now be rejected (large-component matrices only; inferred, not run): test it.
- 2026-12-04, maintainer: push PySCF at the 1.7.0 sync if everything else passes, stating the old thread-dependent
  test_krgasscf_scf_fci_relativistic_and_ecp_edf failure in the commit message; do not change its tolerance.
- 2026-12-04, maintainer: hosts converge with 1.7.1: sync all five again after it is released.

## 1.7.1 sync (maintainer, 2026-12-05, "all default")
After the 1.7.1 release, push the PySCF update to the maintainer's fork with the old thread-dependent KRGASSCF symmetry
test failure stated (it fails before and after the change); do not change its tolerance.
Maintainer ("default", 2026-12-05): one new job syncs the five hosts and updates the site pages, one after another, as
soon as the 1.7.1 release is out.

## Prep notes for the post-release sync job (main, 2026-12-05, read-only checks)
- CP2K, `src/aim_cp2k_bridge.F` (branch ecbrown, 539e7c8a00): the native crystal block runs only inside
  `IF (C_ASSOCIATED(cr_ptr))`, with no ELSE. libaim 1.7.1 returns NULL for compressed BCC Li and rock-salt LiH cells,
  so CP2K would then print no crystal analysis and say nothing. Add a message naming the refusal.
- PySCF `pyscf/aim/bridge.py` raises RuntimeError on a NULL crystal handle; extend the message to name the 1.7.1
  compressed-cell refusal.
- CP2K's crystal line "Maximal Wedge & C1 Verified" (bridge lines 555-582) stays meaningful in 1.7.1:
  aim_crystal_integrate_cell_flat still uses the cubic octants for AIM_SYM_MAXIMAL when
  aim_crystal_keeps_cubic_group passes, and the full sphere for C1 (read at 361c56c). No change. The molecular
  symmetric call ignores the mode in 1.7.1; CP2K prints no molecular symmetry claim.
- Site: `atlas-tetrahedrane.html` describes the projected symmetric mode (computed with an earlier version); check its
  wording against 1.7.1.
- `aim_host_basins.c` in cp2k, dalton, dirac and OpenMolcas: the header comment says the two-point mirror test stays
  exposed until libaim 1.7.1. After the release, update the comment and re-check whether the per-atom workaround is
  still needed.
- Site: `conventions.html` states symmetry reuse by default (AIM_SYM_MAXIMAL, "do not compute what you can project");
  1.7.1 turns the shortcuts off. Check `qa-h2o-lcao-zero-ode.html` ("exact mirror planes as a special case") against
  1.7.1. Pages stating results from earlier library versions keep their provenance.
- H2+ reruns: find the library-based H2+/HD+ numbers that used symmetric integration on asymmetric densities
  (`research-bader-keith.html` uses aim_integrate_basins; its finite-mass rows come from aim_h2p_lchem_max).
