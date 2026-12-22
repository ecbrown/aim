<!-- Copyright (C) 2026 Eric C. Brown -->
# Standalone capabilities

AIM is a C17 library and command-line program for finding critical points and zero-flux regions of a supplied quantum state or density, then evaluating properties that the supplied state and Hamiltonian actually determine. It can run without a quantum-chemistry host. The audit records passed checks, unresolved integration, and unavailable observables separately; a partial result is not a failed calculation, but it is not a complete closure either.

## Start with a wavefunction

For a compatible molecular WFX file, a basic density analysis is:

```sh
aim inspect molecule.wfx
aim run molecule.wfx --h5 molecule.aimh5 --json molecule.json --bie off --symmetry auto
aim verify --audit molecule.aimh5
```

WFX is the usual interchange choice when the calculation comes from another program. AIM also reads scalar `.wfn` and wide-WFN files, and can read/write its HDF5 container (`.aimh5`) when built with HDF5. AIM-H5 can retain state identities, reduced density matrices, operator records, and analysis results that ordinary WFX may not carry. JSON is useful for summaries and downstream visualization; it does not replace a native checkpoint or an AIM-H5 file when additional state data are required. The library also accepts in-memory Gaussian orbital data and density callbacks. The hosted distribution provides the same library through generated `aim.h` and `aim.c` files.

The in-library geometry-to-SCF constructor is useful for code and partitioning controls. Its built-in basis is explicitly a code-test basis; use a host-computed state for chemical energies or response properties. For a custom finite-basis calculation, provide the basis and state through the public constructors or load a compatible wavefunction instead.

## Topology and regional properties

For a molecular scalar density, AIM searches for density critical points, traces paths, and adaptively integrates basins. Automatic symmetry is the normal mode: AIM reports the operations it accepts for the state and uses those operations in supported calculations. The search is deterministic, but a multistart search is not a proof that every critical point was found. Read its flags, box-boundary samples, local checks, and the reported Poincaré–Hopf sum with the result. A mismatch, an attractor at the search-box boundary, or an unresolved local check means the graph needs further examination.

Population and energy closures are reported as raw residuals. AIM does not force basin rows to sum to a reference by rescaling them. Adaptive quadrature reports its estimates and unresolved limits so that numerical closure can be judged against the chosen accuracy.

Basin interaction energies (BIE) require more than a one-particle density. They need a pair density or reduced density matrices that match the selected state, plus the operator and energy information required by the chosen route. A one-electron state has an exact zero pair density; a certified determinant may supply its exchange pair. Correlated states require state-matched pair data. If these are absent, inconsistent, or incompatible with the operator, `--bie auto` preserves the available topology and populations and records why BIE is unavailable. `--bie on` requires the requested energy route and refuses unsupported or unconverged cases. It does not infer a pair density from occupations or substitute another energy partition. Four-component field energies have additional state, operator, and regional requirements; a scalar WFX or a density-only spinor export does not by itself meet them.

## States, response, and other domains

The scalar finite-basis APIs include self-consistent-field and spin-pure GASSCF/CASSCF/RASSCF calculations, state interaction, active-space selection, and selected electric and magnetic response properties. The state-averaged scalar solver accepts roots with distinct spin identities sharing an orbital frame; documented finite-model symmetry controls include singlet/triplet roots. The scalar state-averaged electric-response routine has a narrower same-spin state-set contract and does not imply mixed-spin response. The magnetic response API is defined for a real closed-shell stationary determinant or a one-electron ground state; other states are refused. A separate Kramers-restricted route has finite double-group and fixed-positive-energy-span contracts; its documented coupled-response control is a particular finite-basis H4(2+) model, not general geometry or frequency-dependent response. GASSCF reports convergence, spin, and symmetry constraints rather than silently accepting a last iteration as converged.

Four-component WFX states can be analyzed through their spatial probability density, `J^0`, and applicable current or regional APIs. The Hamiltonian, speed of light, spinor components, and pair data must remain explicit. A spatial slice result is not by itself an all-orders derivation of a four-component moving boundary.

The multicomponent interfaces distinguish species densities and one-body marginals from the joint many-particle state. A marginal can support its own real-space analysis; it does not determine a joint-manifold topology, a higher-rank RDM, or every interspecies energy. Those observables require the matching joint state and its required density matrices.

Frame-based APIs can evaluate fields and search for four-dimensional critical points when time-resolved frames and their times are supplied. A stationary field embeds as a rank-three ridge with an exact time tangent, not as an isolated rank-four event. These interfaces do not propagate a general time-dependent quantum state or, by themselves, establish the moving-boundary flux and action needed for a worldtube balance.

Periodic analysis is a separate API with periodic-cell topology, zero-flux checks, and cell integration for supported crystal models and symmetry-compatible cells. It is not a general-purpose solid-state wavefunction importer for every basis, k-point mesh, or space group.

## Examples of bounded numerical checks

These examples show how a result is checked in a named finite model; their tolerances are not defaults for every molecule or operator.

- In the stored RHF/6-31G* water example, the determinant supplies the pair density. Its whole-space AO energy is compared with the stored PySCF energy at `1e-6` Ha; the population allowance is `1e-4` electrons and the regional energy comparison uses `3e-3` Ha. The regional-minus-molecular residual is also checked against reported radial and angular estimates. See the [water control description](../../manual/aim-tests.adoc).
- For the point-nucleus H2 two-centre DCB case, the documented regional field result is `-0.531961148336879` Ha per basin, with summed field-minus-analytic residual `-2.53e-12` Ha. This is a stationary two-electron determinant with certified finite symmetry and a matched operator record. A separate synthetic three-centre DCB control reports raw population closure `8.919e-10` electrons and energy closure `2.482e-5` Ha; its estimated total energy error is `2.628e-4` Ha. These figures describe those controls only. See [four-component examples and limits](../../manual/aim-tests.adoc) and [operator and route conventions](../../CONVENTIONS.md).
- A driven four-component selector model checks a rank-four spacetime Hessian at a temporal extremum and checks mixed time-space derivatives against a `1e-8` finite-difference bound. A stationary spatial critical point instead embeds as a rank-three time ridge. This is a derivative/model control, not a general propagation or moving-worldtube result. See the [selector-field source](../../tests/test_selector_fields.c) and [spacetime manual](../../manual/spacetime.adoc).
- In a seven-orbital STO-3G water model, the full valence singlet CAS(8,6) contains 225 determinants in its fixed spin-projection sector. The four-operation C2v optimization and unreduced solve differed by `1.42e-14` Ha in the documented instrumented comparison; maximum 1- and 2-RDM differences were `2.45e-11` and `4.91e-11`. This checks one small exact finite model, not basis-set convergence. [GASSCF derivation and limits](../../manual/native-analytic-qc.adoc) · [control source](../../tests/test_gasscf_sym.c)

## Practical limits

The public primitive representation supports total angular momentum through `l = 16`; classic and wide `.wfn` type assignments are limited to `l <= 6`. File compatibility also depends on which state and optional records a producer writes. Keep the original host checkpoint when exact root identity, spinor/current data, RDMs, or frame data matter, and inspect the AIM report for the state actually loaded.

Host integrations are a separate, case-by-case preview. A program being listed or buildable does not mean every method, export route, or observable is supported. Each [program guide](programs/) and [rolling result](https://ftp.ericcbrown.com/pub/aim/zoo/rolling/index.html) describes its own state, operator, file route, and checked observables.

## Further reading and implementation examples

- [Manual quick start and basin construction](../../manual/index.adoc)
- [What the numerical controls measure](../../manual/aim-tests.adoc)
- [Mathematical and file-format conventions](../../CONVENTIONS.md)
- [Wavefunction and state constructors](../../include/aim/wfn.h) · [topology and density-source APIs](../../include/aim/topology.h) · [response and GASSCF APIs](../../include/aim/observables.h)
- [Scalar water basin control](../../tests/test_basins_h2o.c) · [BIE partition checks](../../tests/test_bie_partition.c) · [four-component regional controls](../../tests/test_4c_adaptive_regional.c) · [multicomponent checks](../../tests/test_mc_aim.c) · [frame-based spacetime controls](../../tests/test_selector_fields.c)
