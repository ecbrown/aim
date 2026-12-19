# AIM Authoritative Conventions, Seven Principles, & AIM-WFX-3.0 Standard

Every C17 translation unit, public header, Wolfram Language 15 package, out-of-source evaluated Wolfram Notebook, CTest target, standalone example, DIRAC wavefunction exporter, scene file, and HTML article in `AIM` consults this single document as the authoritative specification for architectural principles, units, signs, basis orderings, wavefunction file formats (`.wfn`, `Wide-WFN`, and `AIM-WFX-3.0`), linear-algebra fallback tiers, periodic-crystal topology, and language boundaries.

---

## 1. Triple-Stack Architecture & Three-Tier Linear Algebra

1. **Stack 1 — Portable ISO C17 (`include/aim.h` + `include/aim/*.h`, modular `src/*.c`, and single-file hosted copy `build/hosted/{aim.h,aim.c}`):**
   - Compiled strictly under `-std=c17 -Werror=vla` on `gcc`, `clang`, `AppleClang`, and `icx`, and `/std:c17` on `MSVC` across Windows, Linux, macOS, FreeBSD, OpenBSD, NetBSD, and DragonFly BSD.
   - Zero variable-length arrays (`VLA`), zero C99 `_Complex` / `<complex.h>`, zero C11 `<threads.h>`, and zero mutable global or file-scope state, except for the function-local C17 atomic cache in `aim_linalg_int_bits`, which publishes the detected BLAS integer ABI once so every math operation does not repeat a LAPACK probe. Source and header filenames in `include/`, `src/`, `tests/`, and `examples/` are strictly lowercase with zero case-insensitive filename collisions.
   - Modular source files in `src/` compile into `libaim` (`SHARED`) and `libaim_static` (`STATIC`), while a pure-CMake hosted bundle target (`tools/bundle_hosted_aim.cmake`) emits a single drop-in `aim.h` + `aim.c` pair inside `${CMAKE_BINARY_DIR}/hosted/` for one-file embedding into external quantum-chemistry codes.
   - Parallel execution supports five backends via opaque `aim_ctx`: `AIM_EXEC_SERIAL` (`0`), `AIM_EXEC_OPENMP` (`1`), `AIM_EXEC_OSTHREAD` (`2`, `_WIN32` threads on Windows and `pthread` on POSIX), `AIM_EXEC_CUSTOM` (`3`, caller-provided `aim_executor_fn` callback, which calls the body for disjoint ranges within `[0, n_items)` that together cover every item once and returns after all of them have returned; the library does not check the ranges), and `AIM_EXEC_GCD` (`4`, Apple's Grand Central Dispatch, falling back to OS threads elsewhere). GCD uses stable contiguous worker partitions so scratch ownership and reduction order remain tied to logical worker IDs. A worker of `aim_eval_density_batch` or `aim_eval_maxwell_fields_batch` that cannot allocate its scratch makes the call return `AIM_ERR_NOMEM`, never `AIM_OK` with points left unwritten; `aim_ias_gauss_maxwell_zero_ode` passes that status on from each of its requests.
2. **Strict Language Gate & Approved Host Adapters (`sync_hosted_library`):**
   - Official library code, bindings, CLI, tests, and examples inside `AIM` use **only** ISO C17 (plus CMake, POSIX `/bin/sh`, AsciiDoc/TeX/Lua/HTML/CSS, and offline Python strictly limited to `tools/gen_selector_registry.py`, `tools/gen_ints_reference.py`, and `tools/gen_lebedev.py`). No Wolfram Language (`.wl`/`.wls`/`.nb`), Lean, or runtime Python belongs inside `AIM`.
   - External quantum-chemistry packages embed and link the CMake-generated single-file hosted copy (`aim.h` + `aim.c`) directly in-process via thin host input adapters (`aim_wfn_create_raw_prims` / `aim_wfn_create_gto` / `aim_crystal_*`), eliminating mandatory disk I/O while maintaining exact bit-parity with `AIM-WFX-3.0` file interchange:
     1. **`DIRAC`** (`src/aim/{aim.h,aim.c}` + `iso_c_binding` `src/prp/aim_dirac_bridge.F90`, invoked via `.AIM` under `**PROPERTIES` alongside `.WFX`);
     2. **`Dalton`** (`DALTON/aim/{aim.h,aim.c}` + `iso_c_binding` inside `**AIM` via `.AIM` / `.IQA3D` (Dalton's own keyword name) even when `.NOWFX` is active, alongside `.WFX`);
     3. **`OpenMolcas`** (`src/aim_util/{aim.h,aim.c,aim_molcas_bridge.F90}`, invoked in-memory from `RASSCF` `KR-SA-GASSCF` and `RASSI` alongside `WFXExport`);
     4. **`PySCF`** (`pyscf/lib/aim/{aim.h,aim.c}` built into `libaim.so` + `pyscf.aim` supporting raw `Mole`/`Cell` geometry Auto-mode calls, `SCF`, `FCI`, `CASSCF`/`KRGASSCF`, `X2C`/`4c`, and `pyscf.pbc` solids, alongside `pyscf.tools.wfx_format`).
3. **Three-Tier BLAS / LAPACK `#ifdef` Contract (`src/aim_linalg.c`):**
   - **Tier 1 (`AIM_LINALG_SYSTEM`, `-DAIM_USE_SYSTEM_BLAS=ON`):** Prefers oneMKL when an installed package matches the target architecture and passes the link probe (`AIM_PREFER_MKL=ON` by default), then chooses a provider compatible with the requested BLAS integer ABI. On Apple, AIM uses Accelerate's typed CBLAS and LAPACK interfaces rather than generic Fortran declarations; native Apple Silicon builds use Accelerate when no compatible vendor package is present. Accelerate precedes OpenBLAS whenever its selected typed ABI matches the requested provider ABI. Otherwise, CMake checks a matching ILP64 OpenBLAS before falling back to an allowed LP64 provider. Explicit Accelerate ILP64 is mandatory when requested and requires `ACCELERATE_NEW_LAPACK`, `ACCELERATE_LAPACK_ILP64`, and a macOS 26.0 or newer deployment target. Other platforms prefer compatible OpenBLAS before generic system BLAS/LAPACK. CMake verifies the full BLAS/LAPACK symbol set used by generic providers and enables grouped CBLAS GEMM only when the selected provider links its batch symbol. Generic Fortran providers must pass the runtime integer-width probe before external dispatch; Accelerate's width comes from its declared integer type. If no provider or compatible ABI is available, the pure-C17 kernels remain active.
   - Set `AIM_OPENBLAS_ROOT` to an external OpenBLAS install prefix to select that library and its matching headers ahead of discovered providers. `tools/build_openblas_aim.sh <source-dir> <install-prefix>` downloads pinned OpenBLAS 0.3.34, applies the DYNAMIC_ARCH grouped-GEMM pointer-resolution fix, and builds it outside the AIM tree. CMake runs a configure-time grouped-entry safety probe; when the entry passes, CTest adds `c_cblas_dgemm_batch` to check singleton `beta=0`, nonzero beta, multiple products, and multiple groups with different shapes.
   - OpenBLAS grouped GEMM remains behind a measured work cutoff: AIM uses it only when `m*n*k > 1,000,000`, beyond OpenBLAS's grouped small-kernel path. Smaller batches use direct CBLAS calls or AIM's fixed-size kernels; the measured OpenBLAS grouped path is slower there. oneMKL keeps its separately measured grouped path.
   - The non-batched facade keeps 1–4 element vector operations and 1×1 through 4×4 GEMM, GEMV, GER, LU, Cholesky, and symmetric eigensystems in C17 kernels. Grouped GEMM can use a compatible vendor batch routine when available.
   - Oversized ILP64 GEMM calls can be panel-tiled and packed for an LP64 provider; global LAPACK factorizations and eigensystems cannot be split this way and are range-checked against the selected solver ABI.
   - **Tier 2 (`AIM_LINALG_FETCH`, `-DAIM_FETCH_LAPACK=ON`):** Optional CMake `FetchContent` build of `Reference-LAPACK` when a Fortran compiler is available (falling back cleanly to Tier 3 on pure-C toolchains such as `MSVC`).
   - **Tier 3 (`AIM_LINALG_INTERNAL`, always compiled in and forced under `-DAIM_FORCE_INTERNAL_MATHLIB=1`):** Self-contained pure-C17 fallback loops provide `dgemm`, Level-1 vector operations, `dgemv`, Cholesky, pivoted LU, symmetric/Hermitian/quaternion eigensolvers, and the real-space solver utilities. The small C17 kernels are used for their documented sizes regardless of an external provider; larger supported operations dispatch only after the provider ABI is validated. Unsupported batch forms use corresponding scalar BLAS calls. A shared matrix applied to multiple independent vectors is packed as one GEMM. Unrelated Level-1/2 operations stay in their native form and are not padded into artificial GEMMs.

When GNU GLOBAL, Universal Ctags, and a POSIX shell are available, CMake's `aim_gtags` `ALL` target refreshes `GTAGS`, `GRTAGS`, and `GPATH` with `GTAGSLABEL=new-ctags`. It generates the candidate-file list in the build tree and prunes `.git`, `upload`, and every `build*` directory, so private handoff files and build artifacts are not traversed. The generated database is ignored by git. These tools remain optional for portable builds.

### 1.4 AI Harness & Zero-Attribution Policy

Automated engineering agents and verification workflows are first-class citizens in `aim`, configured cleanly through repository-local specifications without vendor lock-in:

- **`AGENTS.md` (canonical) & `CLAUDE.md` (`@AGENTS.md` shim):** Define project invariants, out-of-source `-j 8` CMake/CTest gates, `.aimh5` container conventions, seat-guarded Wolfram 15 runs, isolated `AIM_QC_<PROG>` builds, and out-of-repo heavy asset hosting (`https://ftp.ericcbrown.com/pub/aim`).
- **Project Skills (`.agents/skills/*/SKILL.md`):** Focused, tool-neutral playbooks (`aim-verification-harness`, `aim-qc-host-integration`, `aim-manual-provenance`).
- **Zero AI Attribution:** Never insert AI/model/tool attribution lines, generated-by banners, or `Co-authored-by:` trailers in commits, code, headers, or manual prose. Scientific rigor and verified output alone govern acceptance.

---

## 2. The Seven Enshrined Architectural Principles

1. **Principle 1 — Do Not Compute What You Can Project (Maximal Symmetry + Explicit `C1` + Full-Orbit Unfolding):**
   - For a supported `AIM_SYM_MAXIMAL` path, certify the operations that preserve the represented field and requested observable. Integrate one representative per certified orbit and reconstruct the full orbit algebraically.
   - Provide `AIM_SYM_C1` as the independent calculation and test projected observables against it.
   - **One state per run.** The run driver certifies the group once on the state it is given and installs the result on the
     context (`aim_sym_state`, `src/aim_sym_state.c`); critical points, bond paths, the basin flow, the BIE and the AOM take
     their group from it (`aim_sym_get_wfn`, `_source`, `_4c`), and a library call outside a run certifies on its own. A run
     makes one certificate evaluation, which the context counts (`c_sym_state`).
   - **Certificate and tolerance.** Where orbitals exist the certificate is the orbital-space proof
     (`certificate_kind` orbital, `src/aim_sym_orbital.c`): the matrix of the operation on the orbitals,
     $U_{mn} = \langle\phi_m|g\,\phi_n\rangle = (C^{T} S\,T\,C)_{mn}$ with $T$ the action on the shells (a shell at $a$ goes to
     the shell at $g(a)$ with its exponents, and its functions mix by the matrix of $R$ on the polynomials of degree $l$: the
     Wigner matrix of the real spherical shells, the symmetric tensor power for Cartesian ones). The density, the spin
     density and the determinant pair density are invariant exactly when $U$ is unitary on the occupied space of each spin
     channel and commutes with the occupations, at every point and for every derivative. Each operation is held to the
     leakage of the image of the occupied space out of itself, $\sqrt{\lambda_{\max}(L^{T} S L)}$ with
     $L = T C - C U$ formed directly: the sine of the largest principal angle, a first-order measure like a density
     residual. $\max|U^{T}U - 1|$ is that number squared, which sits at the rounding floor $10^{-15}$ for a leak of
     $3\times10^{-8}$ and cannot resolve $10^{-8}$, so it is reported and does not decide. A state with no orbitals
     (grids, multiwavelets), with complex orbitals, EDF core densities, a correlated pair density or a spin density matrix,
     or whose basis is not mapped onto itself keeps the *sampling* test (a stencil of probe points: $\rho$,
     $\nabla\rho$, $\nabla\nabla\rho$, $G$, $K$, spin density, current, 1-RDM and XC pair terms) with a site-local sentinel
     (eight points about the representative of every atom orbit at 0.3 of its nearest-neighbour distance, evaluated against
     their images); the report labels it "sampling" and says why the orbitals were not used. The Kramers spinors of a
     four-component state have the same proof: an operation acts on both components by the SU(2) lift of its proper part
     (a quaternion with the scalar part $\geq 0$, so that $u\,\sigma_k u^{\dagger} = \sum_b R_{bk}\sigma_b$ and the spin turns as an
     axial vector), the small component carries the parity of an improper operation, and the primitives of each component basis
     map onto shells as for orbitals. The lifts multiply as the operations do up to a sign, and the table of signs is checked
     to be a cocycle (the double group, `aim_sym_double_group_signs`); the matrices of the group on the occupied spinors are
     held to the same leakage and to the commutator with the 1-RDM, which is where a state whose spin frame is the laboratory's
     (a spin-polarized spinor, or the tilted test pair) loses operations that $\rho$, $\nabla\rho$ and $\mathbf{j}$ keep. The
     sampling test remains for four-component states with a correlated pair density or a basis that is not on complete shells,
     and says so. The density is held to ten times the SCF density
     convergence that the state declares (`<AIM SCF Density Convergence>` in WFX, `/system/scf_density_convergence` in AIM-H5;
     the native SCF declares its gradient tolerance), to `1e-8` when none is declared, and `--sym-state-tol` overrides both.
     Declared fields and masses are held to `sym.state_tol` and the atoms to `sym.geom_tol`. Nothing is symmetrized: an
     operation passes at its tolerance or is rejected, and every rejected operation is reported with its worst relative
     residual, flagged as a near miss when it is within a factor $10^3$ of the tolerance, with the `--sym-state-tol` that
     would certify it.
   - **The group is chosen from the declared Hamiltonian first and verified on the state.** Parity-violating terms remove
     improper operations; a magnetic field keeps the field-preserving operations (time reversal is antiunitary and is
     reported as not evaluated); point charges, ghosts and embedding that are not listed as centres are not visible in the
     metadata and are reported as not evaluated, never silently, and so is the spinor double group wherever the sampling test
     is used. A listed centre is part of the
     declared geometry that the group is found for, and an operation must take it onto a listed centre of the same charge,
     unless nothing of the declared state sees it: zero nuclear charge (a point charge has one), no basis function and no
     core-density term on it, and no velocity. Such an inert centre is left out of the geometry (the pivot and the matching), so
     H-H with an unused ghost 10 A away is $D_{\infty h}$, as it is without the ghost; a ghost that carries a basis function
     (a counterpoise ghost) is part of the geometry even when no orbital uses the function, and it lowers the group (to
     $C_{\infty v}$ for that H-H). An inert centre maps to itself in the atom permutation of every operation. The planes the
     certificate lists are each a symmetry of the state, not a fixed set of three. The exact coordinate reflections of the
     primitive/channel proof (`n_bk_mirror_planes`, used by the diagnostic force and the web build) leave a centre out by the
     same two criteria, no charge and no function.
   - **Sites.** A stage that works with derived sites (attractors, critical points, partition centres) uses the operations
     that take its sites onto its sites within `sym.site_tol` (default: the larger of $10\,$`sym.geom_tol` and $100$ times
     the state tolerance in use), closed to a group, and records the operations it leaves out. One site off its image costs
     the operations that need it, not the group.
   - **Report.** Every run prints one summary line (group, operations used of found, the rejected operations with the worst
     residual, certificate kind, tolerance and its source) and writes `/aim/symmetry` in the `.aimh5`. `--symmetry auto|report|off`
     chooses the mode: `auto` projects what is certified, `report` certifies and reports and computes in `C1`, `off` skips the
     certificate; `--c1` is the alias of `off`.
   - **Molecular scope:** the flow takes the group of the shared state's certificate (the coefficient-level signed
     permutations of `aim_wfn_detect_bk_reflections` feed the WASM export, the force diagnostic and the default sector
     centre only). It projects basin rows from the largest subgroup under which the searched attractors form complete orbits
     and otherwise computes all listed basins in `C1`. A representative whose stabilizer contains a rotation, a mirror plane
     in any orientation, the inversion or a rotoreflection integrates a *wedge* of its stabilizer: an exact fundamental
     domain of the largest subgroup that keeps one axis as a line (the rotations about it, the mirror planes through it and the
     operations that reverse it), which is a rectangle of the flow's chart (polar coordinate $z$ from $-1$ to $0$ or $1$,
     azimuth from $0$ to $2\pi/n$) and counts $|H|$ times: $C_{2v}$ 4, $C_{3v}$ 6, $D_{2d}$, $D_{2h}$ and the carbon of
     $T_d$ methane 8, $O_h$ 16, $D_{6h}$ 24, $D_\infty h$ 32. The wedge is built from the operations of the group, not from
     the Cartesian axes, so a molecule rotated rigidly has the same wedge (fold, tiling and projector are checked on 27 point
     groups in both orientations, `c_flow_wedge`); the cubic and icosahedral groups use their largest axial subgroup (the
     fundamental domain of $T_d$ itself, a spherical triangle, is not a rectangle of the chart). The chart is $z = 2t^4 - 1$, which
     resolves its pole $z = -1$ well, and a singular direction of the flow (the direction towards another attractor, where the
     integrand diverges as a power of the angular distance, about $\theta^{-1.9}$ for the bonds of methane) is placed
     there when the axis passes through one; the initial grid of patches is cut along the lines through the others, so that
     the quadrature samples them at the distance of the end nodes, which shrinks with every bisection. A patch with such a
     direction inside it can miss the peak with both of its rules, so that the estimate is small where the error is not
     (methane's carbon at a tolerance of 1e-3 converged on a quarter sphere to a population 5e-3 low, claiming 8e-4); with the
     cuts the claims bracket the errors, the carbon of methane does not converge below an estimate of about 1e-3
     with or without the wedge, and the basins that do converge agree with the C1 run within twice the sum of the reported
     errors. The scalar properties are those of the sphere; the dipole of the basin is projected on the subspace the whole
     stabilizer leaves invariant (the error estimates are carried by the absolute values of the projector). The wedge is
     proved at run time: streams launched along the images of eight directions of the wedge under every one of its operations
     must carry the same integrals (relative disagreement below ten times the population tolerance, at least 1e-6); the
     operations that disagree are dropped, the rest closed, the wedge rebuilt, down to the whole sphere, and the state notes
     the stage `flow wedge` and says in its summary that streams along the images disagree and a subgroup is used. The saving
     is that of the singular directions the wedge resolves, not of its area: water's oxygen needs 0.6, ammonia's nitrogen
     0.6, methane's carbon 0.56 and ethylene's carbon 0.25 of the streams of the sphere, $N_2$ 0.08. The projection copies scalar
     basin integrals and transforms the Cartesian dipole as a vector. The scalar BIE takes each basin's sector samples once, with the weight of their images, and copies the
     values of a basin that is the image of another from the flow's own map (`basin.bie_sector_fold`, default on;
     `/aim/basins/n_points` of an image is its representative's); the four-component BIE uses the points as sources and always takes the full image set. The AOM evaluates the
     orbitals on the grids of the orbit representatives only and gives an atom that is the image of another
     $U(g)\,S_A\,U(g)^{T}$ of its overlap matrix when the active orbitals map onto themselves within the state tolerance;
     on a representative's grid, turned into the frame of its stabilizer, only one point of each orbit of the stabilizer
     operations that are signed permutations in that frame is classified (the ascent that dominates the stage) and given orbital
     values, a sample of the points left out is classified and compared with the image of the owner at run time, and the grid
     is sorted in full if one differs (`obs.partner_rotation`, default on; off sums every point of the same oriented grids,
     which is what the rotated matrices are tested against). The points of the pair term $V_{xc}(A,B)$ are built the same way
     (the owner of an image point is the image of its representative's owner, checked on a sample; the pair sum needs the
     orbitals at every point, so they are evaluated there). Pair terms, the spin-spin coupling tensors $J(A,B)$ with their
     terms on each basin and the four-component $F(A,B)$ behind $\delta(A,B)$, are formed for one pair of each orbit of the
     pairs under the group and copied to the others (rotated, and transposed when the operation exchanges the two sites; the
     same switch). Currents and tensor fields require their own invariance checks. Crystals keep the octant rule and torus topology only where the cubic group maps the lattice,
     atoms, and k set (including weights and occupations) onto themselves, and constructors refuse cells whose lattice
     sums would be cut short or whose constants are not positive finite numbers, without substituting a default cell.
     In 1.6.0 and 1.7.0 a symmetry was accepted after the density agreed at two points near the nuclei, which could copy
     one atom onto an inequivalent one. Before 0.0.2 the inversion was classified as an $x$ mirror (every centrosymmetric
     molecule lost its true $x$ plane, and an atom at an inversion centre had its dipole multiplied by the fold and its BIE
     samples reflected about one plane); a mirror has eigenvalues $(+1,+1,-1)$ and trace $+1$.
   - **Critical points.** With a group of more than one operation the search of the exact density (`aim_cps_search_ext`)
     looks for one point of each orbit. A seed that names a place (a nucleus, the near-nuclear maximum, a point on a line
     between two nuclei of a unique pair, the centroid of a triple or quadruple, a point on the Hessian axes of a point
     found, the midpoint of two points found) is started once for each orbit of such places, and a seed that fills space
     (the shells about a nucleus of each orbit, the micro-shell about a point near a nucleus, the axes of a degenerate
     eigenvalue of the Hessian, the Halton points of the box) is kept in the fundamental domain of the group, or of the
     stabilizer of the point it surrounds, which leaves it the density per unit of volume that the full set has. The
     points a Newton iteration reaches are unfolded by the group, one point of an orbit being the representative of the
     others (a point that a seed reaches at an image of a point already found is not a second representative). One image
     of every orbit is evaluated before the others are listed: the Newton step there is at most the site tolerance of the
     state, and the density and the eigenvalues of the Hessian agree with the representative's to the larger of $10^{-6}$
     and ten times the state tolerance. An orbit that fails is not unfolded; its images are started as seeds, and the
     search counts it (`aim_cps_ext.n_orbits_explicit`). The mesh of 41 x 41 points on each face of the box is evaluated
     once for each orbit of its points under the group, and the connectivity paths of the maxima are followed from one
     bond point of each orbit. A box that the group does not map onto itself (the bounding box of a ring of three
     hydrogens is not invariant under $C_3$) leaves most of that mesh in orbits of one point, so that the mesh, which is
     10 086 of the density calls of a search of water without symmetry, is the one part of the search that the group
     divides by less than its order. The multipole approximate density samples one center of each orbit and rotates the
     real-harmonic coefficients of the others ($D^l(R)$, $l \le l_{\max}$, built from the harmonics of the module itself,
     so that improper operations are included), projects the coefficients of a sampled center onto the harmonics that its
     stabilizer leaves invariant (the angular rule of the build is invariant under the signed permutations of the axes and
     under no other operation) and so is invariant under the group to rounding; the seeded search refines one candidate of
     each orbit on the density, checks one image as above, and starts the zone search from the representatives.
     `--symmetry off` and the `report` mode run the search as it was, and `c_cps_orbit` gives the work of the two for six
     molecules.
   - **Four-component runs.** A four-component run takes its group from one four-component certificate for the flow, the
     orbits of its basins and its molecular reference. A library call certifies once, installs the state for the call and
     removes it; with ghost centres the group of the state acts on the real centres, which are those the flow sees. A basin
     that is the image of another has the $V_{\mathrm{ne}}$, $V_{\mathrm{ee}}$ and energies of its representative. Its density
     pass, its $V_{\mathrm{ne}}$ and its share of the compression are skipped when its sample points are verified, point by point,
     to be the images of the representative's under an operation of the group, and are computed as before when they are not;
     the orbital-resolved overlap $S_A(p,q)$ is accumulated on the points of every basin, because it rotates with the spinor
     representation, which the state does not yet certify. An orbit member whose population differs from its representative's
     by more than the flow's tolerance, that is a nucleus where the representative is not, whose nucleus the operation does
     not carry onto its own, or whose charge differs, is computed on its own. The certificate tests scalar observables, and
     the Gaunt and Breit terms contract the spin structure, which a state that is not covariant under the joint rotation of
     space and spin does not carry through an operation that the certificate accepts: the copy of the two-electron terms is
     therefore checked at run time, at a few of the representative's points of largest $w\rho$ and at their images, term by
     term on its own scale (a difference above $10^{-4}$ refuses the operation, its basins are computed on their own, and the
     summary line of the run says how many).
   - **Native SCF and integrals** (`src/aim_ints_sym.c`, `src/aim_ints_md.c`). The Coulomb and exchange matrices of
     `aim_wfn_from_geometry` come from one shell quartet per orbit of the group that the nuclei, the field, the basis, $S$ and
     the core Hamiltonian share. The group is that of the nuclear frame and the field (the engine of the symmetry state),
     cut to the operations that map the basis onto itself and leave $S$ and $H$ invariant to $10^{-10}$ of each element's
     own scale (the geometric mean of its two diagonal elements): a geometry that is symmetric to `sym.geom_tol` and not to
     that is not symmetric for the integrals, and the operations that need the atom are dropped, with the reason in the
     report. An operation acts on the AOs by the Wigner matrices of each shell, computed from the shell's own function
     table (rotation of the Cartesian monomials restricted to the span of its functions: real or Cartesian shells, any
     normalisation, any orientation). A quartet stands for its orbit with the weight $|G|/|\mathrm{stab}|$ and the finished
     $J$ and $K$ are projected, $P[X] = |G|^{-1}\sum_g T(g)^t X T(g)$. Every iteration measures the invariance defect of its
     density under each operation ($10^{-9}$) and builds in the largest group under which it is invariant, and in $C_1$ when
     that is the identity or when the operations move no shell (the plane of a planar molecule acts only inside blocks):
     nothing is symmetrized, and the trajectory of the SCF is that of `--symmetry off` to rounding. The first reduced build
     of each group is compared with explicit integrals on a few shell-pair blocks and a difference drops the group.
     `--symmetry report` and `off` (`--c1`) build in $C_1$. The work is counted in shell quartets that pass the
     Cauchy–Schwarz screen (`aim_wfn.scf_sym`): it shrinks by the order of the group that acts on the *shells*, not by
     $|G|$ (water $C_{2v}$ by 2, ethylene $D_{2h}$ by 4, methane $T_d$ by 9.7, benzene $D_{6h}$ by 11.4 per build), and a
     core-Hamiltonian guess that occupies one component of a degenerate pair (benzene, triplet O$_2$) leaves the density
     invariant under a subgroup until the SCF converges.
   - **Density grids: periodic cells and isolated boxes** (`src/aim_grid_sym.c`, `aim_solid_h5.c`, `aim_uniform_grid.c`). The
     group is the space group of the lattice and the nuclei (`aim_sym_crystal_space_group`) for a cell and the point group of the
     nuclei for a box, cut to the operations that the grid admits and certified on the density array. The cell-wise rule of two
     Gauss points per axis is closed only under signed permutations of the axes with a shift of whole data nodes (a reflection
     of a box about its centre), so only those are used and the others are counted as not on the grid (the rotations of a
     hexagonal cell). An operation that takes every data node to a node of the same value, to `sym.state_tol` of the largest
     density, leaves the cubic B-spline of the array invariant to rounding, which is a proof for the field and not a sample; an
     operation that fails is reported with its residual. The critical-point search takes one seed per orbit of seeds and
     completes what it finds to the orbit (each image is checked: the gradient and the density of the field at it), the
     quadrature classifies one sample per orbit of the samples by an ascent of the gradient and gives the others the image of
     that basin (the attractors must form complete orbits under the operations used), and the polish of the Voronoi faces
     bisects those of one attractor per orbit. A failed check searches and integrates the whole cell. `/aim/basins/periodic` and
     `/aim/basins/uniform_grid` record the operations found, on the grid, certified and used, the tolerance, the residuals, and
     the seeds and samples offered and classified. `--symmetry report` records and `off` (`--c1`) skip the analysis and both
     run in `C1`. k-point reduction applies to no grid route (the host has summed the k points); the built-in Bloch models
     keep the cubic octant rule, and the call of `aim_sym_crystal_space_group` in `aim_sym_crystal.c` is not reached
     (`aim_inv3x3` returns 0 for an inverse; the finder and the call site tested it the other way round, the finder is
     corrected here). The periodic route returns `AIM_ERR_CONVERGE` for every crystal (its topology search is never declared
     exhaustive) and its spline underestimates a density at a nucleus: the reduction is exact against the whole-cell run of the
     same field, which is what `c_grid_sym` compares, and says nothing about either defect.
2. **Principle 2 — Analytic Derivatives and Analytic Integrals Over Finite Differences and Fixed Quadrature:**
   - Spatial derivatives of the basis functions (orders `0..64`, `AIM_AO_JET_MAX_ORDER = 64`, `AIM_AO_JET_NCOMP(64) = 47905`, `aim_eval_ao_jet`, Section 4.5), of the densities of molecular and two-component handles (orders `0..2` in batches, `0..64` judged at one point capped optionally via `jet.max_order` / `--jet-max-order`, `aim_eval_density_jet`, Section 4.6) and of periodic densities (orders `0..2`), McMurchie–Davidson 1-electron ($S, T, V_{\mathrm{ne}}, V_{\mathrm{EDF}}$) and 2-electron ($(\mu\nu|\kappa\lambda)$, $\varphi_e$, $𝐄_e$, $𝐄_\nu$) Gaussian integrals, Melnikov zero-flux surface transport derivatives, coupled-perturbed analytic response (`d^2 E / dF^2`, nuclear magnetic shieldings, cusp derivatives, and 1-electron Hylleraas `d alpha / dR`), and `KS/KR-SA-GASSCF` Z-vector orbital-response gradients are evaluated strictly analytically. Runtime finite differences are banned in library and header sources (`src/`, `include/`) and statically rejected by `aim_lint` (`LINT FD_POLICY`), being permitted solely inside validation tests. Numerical integrations that lack closed-form analytic integrals route exclusively through the centralized error-controlled adaptive quadrature engine in `src/aim_quad.c` (`quad.tol`, `quad.max_radial_panels`, `quad.max_lebedev`); standalone fixed-step or fixed-order quadrature rules (trapezoidal, Simpson, composite midpoint, hardcoded Gauss–Legendre / Gauss–Laguerre / Lebedev counts) are forbidden and statically rejected by `aim_lint`.
   - **Two-tier analytical Gaussian density-fitting accelerator and 3-mode evaluation ladder (`exact`, `polish`, `only`):** Every quantitative and graphical entry point obeys an explicit three-mode evaluation switch (`--df <exact|polish|only>`, with `--df=off` aliasing `exact` and `--cartoon` / `--df=cartoon` aliasing `only`; C ABI `AIM_DF_MODE_{EXACT,POLISH,ONLY}`):
     1. `AIM_DF_MODE_EXACT` (`exact`, default on quantitative and one-shot graphical commands): evaluates the canonical exact wavefunction directly on every path with zero Gaussian-DF fit setup or approximation (multipole splines handle fast CP/basin guiding automatically).
     2. `AIM_DF_MODE_POLISH` (`polish`, opt-in via `--df polish` or auto-selected when explicit `--df-*` fit options are supplied without `--df`): uses the DF representation (reusing cached `/aim/gaussian_df` when present and no refit flags were supplied) for CP seeding, IAS/flow trajectory and mesh prediction, and coarser guided integration, while polishing every CP by exact Newton iteration, every final IAS crossing and Zero-ODE sheet on exact $\nabla\rho$, and every volume basin with a coarse exact difference pass wherever the Cauchy–Schwarz residual exceeds `0.1 * tol` (falling back to exact per panel if uncertified).
     3. `AIM_DF_MODE_ONLY` (`only` / "cartoon world"): drives all CPs, bond paths, IAS meshes, contour slices, WebAssembly/scene exports, and exploratory tables directly from one self-consistent $C^\infty$ DF field with zero exact fallback (never stalling interactive graphics), optional persistence folding of sub-threshold ripples, raw unforced cartoon closure reporting, standalone loading from `/basis/auxiliary_density` + `/approx_density/gaussian_df` without requiring full orbital/2-RDM payloads in memory, and an explicit `eval_mode="df_only"` (`research_grade=0`) watermark across CLI, JSON, `.aimh5`, and scene outputs that `aim verify --qc-energy` and qualification checks refuse (`AIM_ERR_UNSUPPORTED`).
     When GTO or spinor primitives exist, the DF engine uses a dual-source 1-center auxiliary Gaussian basis — consuming a host-supplied auxiliary basis from `.aimh5` (`/basis/auxiliary_density`) or the C ABI when present, and otherwise deterministically auto-generating an `AutoAux` / atomic pivoted-Cholesky (`aCD`) 1-center product set spanning $[2\alpha_{\min}, 2\alpha_{\max}]$ and $L \le 2\ell_{\max}$ across scalar, 4c large/small spinor, ghost/NNA, and `MC-AIM` quantum-nuclear centers via shell-batched occupied/natural-orbital half-transforms (never materializing dense $N_{\mathrm{prim}}^2 N_{\mathrm{aux}}$ arrays). Over this shared auxiliary basis, **Tier 1** computes (a) charge- and dipole-constrained Coulomb-metric coefficients minimizing $(8\pi)^{-1}\int |\delta𝐄|^2\,d^3𝐫$ with `aim_df` Cauchy–Schwarz diagonal residual certificates $r_{\mu\nu}$ and spectral compression $W_{PQ}^{\mathrm{xc}} = \sum_\nu \lambda_\nu c_P^{(\nu)} c_Q^{(\nu)} = \sum_{a=1}^{r_{\mathrm{xc}}} \tilde{\lambda}_a u^{(a)}(u^{(a)})^T$ ($r_{\mathrm{xc}} \le N_{\mathrm{aux}}$) for $\mathcal{O}(N_{\mathrm{aux}})$ Boys–Hermite Punctured-Maxwell `BIE` fields, and (b) charge-constrained $H^1$ Sobolev ($\int (|\delta\rho|^2 + \tau|\nabla\delta\rho|^2)\,d^3𝐫$) coefficients for local $C^\infty$ order-`0..6` jets evaluated via exponent-radius screening and analytical Boys-to-solid-harmonic far-field switching (staging adaptive `hp`/multiwavelet spatial caching and periodic GPW/Ewald DF for `v0.0.3+`). **Tier 2** builds an overlap-whitened positive-semidefinite low-rank auxiliary 1-RDM ($\tilde{\Gamma} \succeq 0$) representing $G(𝐫) \ge 0$, $K(𝐫)$, $L(𝐫)$, currents $𝐉(𝐫)$, and 4c spinors. One Cholesky-factorized auxiliary engine serves scalar $\rho + g_\nu$, 4c Kramers charge ($\rho_L + \rho_S$) plus Dirac 3-current Gaunt/Breit vector modes (`4C-DC`/`DCG`/`DCB`), `MC-AIM` species, and perturbed linear-response densities/currents; `aim_multipole_approx_density` (`/approx_density` v1 radial cubic spline, validated through order 2) remains intact for black-box numerical density callbacks (`MADNESS`/grids) and backward compatibility.
3. **Principle 3 — Pure Functions With Zero Side Effects:**
   - Wavefunction, crystal, and symmetry handles are immutable after construction (`const aim_wfn *`, `const aim_crystal *`). Kernels perform zero hidden I/O, mutate zero global state, and write strictly into caller-supplied output structs/arrays.
4. **Principle 4 — Bit-Deterministic Parallelism:**
   - Parallel basin, surface, and integral reductions accumulate in fixed deterministic index order so `1`-thread serial, `OpenMP`, native OS threads, Apple GCD, and custom host thread-pool runs produce identical IEEE-754 results. A sum is formed over blocks of consecutive work items whose size is a function of the problem alone and the blocks are added in block order; a sum per thread is not allowed, because it adds the items in the order that the schedule gave them to the threads. The Becke partition sums blocks of rays or grid points; the samples that a flow hands to a sink (the BIE collector) arrive in block order from one worker; the BIE sums over a basin's samples are formed over blocks of samples; and the three-centre contraction of the density fit deals its shell pairs into bins that the size of the problem fixes (at most 256), so that a density fit and the BIE computed from it are the same on every number of threads (with a bin per thread the Coulomb coefficients of water moved by up to 14 percent along near-null directions of the auxiliary metric between 1 and 2 threads, and the Hartree and exchange-correlation terms of a density-fit BIE by $6\times10^{-9}$ relative). The J and K builder deals its quartets into fixed batches and holds. `c_flow_determinism` compares bits at 1, 2, 4 and 8 threads and again at 8: the flow of HeH$^+$ (synthetic, and the DIRAC file of the Windows check), of water, and of the density-fit cartoons of HeH$^+$, water and He, and the BIE of a whole project run for water (zero-flux streams) and for its cartoon (partition).
   - **Known limits of the flow, recorded for 0.0.2.x:** the Biegler–König flow of a basin with several bonds to its neighbours, methane's carbon for one, does not converge below an estimate of about $10^{-3}$, with the symmetry wedge or without it: the integrand diverges as $\theta^{-1.9}$ along each bond direction, a patch that contains one can miss the peak with both of its rules, and the initial patches are cut along those directions so that the estimate brackets the error (with no cut a tolerance of $10^{-3}$ converged to a population $5\times10^{-3}$ low); a request tighter than that takes the Becke partition. The native SCF depends on the BLAS thread count (above).
   - **The flow tests its closure.** The error estimates of the flow are embedded-rule differences over the streams that completed, and they do not see a part of the angular domain that no node of either rule samples: at the default tolerance of the density-basins driver the basin of the hydrogen of lithium hydride (6-31G*, a maximum in the tail behind the lithium) claimed $5\times10^{-7}$ with 128 patches and lacked $5.3\times10^{-5}$ electrons, the tail basin lacked $7.6\times10^{-6}$ with a claim of $3.4\times10^{-6}$, and the populations summed $6.1\times10^{-5}$ short of the integral of the density (the ray cubature on the same file closes to $10^{-8}$; the basin of the lithium is exact to $2\times10^{-9}$ in both). Refinement to the cap of 4096 patches leaves $1.1\times10^{-5}$ with an estimate of $9.2\times10^{-6}$. When a loader has computed the integral of the density from the overlap of the orbitals (`norm_n`; not for a cartoon or a wavefunction with core densities, nor for a source), a sum of the populations that misses it by more than the sum of the reported errors, `population_tolerance`, and $10^{4}$ electrons per unit of `density_cutoff` (the density below the cutoff) reports every basin unconverged, because the deficit cannot be given to one, and the default driver then takes the ray path. The closure is a test and not a correction: no population is changed.
   - **Known exceptions to the thread-count rule, recorded and not claimed** (they are on the 0.0.2.x list; the four-component BIE comes before the DIRAC receipts): the four-component BIE (`aim_wfx_4c_bie.c`: per-thread sums of the reference $N$, $T$, $V_{ne}$ and dipole, of the Hartree, Gaunt and Breit terms, of the reference exchange-correlation terms, and of the per-atom $V_{ee}$ parts, added in thread order); the multicomponent basin integrals (`aim_mc.c`: per-thread $N_s$, $G_s$, $K_s$ and volume sums over the samples); and the streaming fallback of the zero-flux flow when the memory for its per-patch sample cache cannot be had (its sink is called from the workers in the order of arrival). Each varies as a sum of $10^5$ to $10^6$ terms does when it is added in another order, about $10^{-13}$ of the result (the scalar BIE of water moved by $1.6\times10^{-13}$ relative with the number of threads before the sums were formed by block); that size has not been measured for these three, and a solve downstream of one of them could amplify it, as the density fit did. The native SCF (`aim_wfn_scf_shells_field`, so `aim_wfn_from_geometry` and `.xyz` input) does not depend on the AIM worker count (ethane in its D3d frame, ethylene in D2h and benzene in D6h: the energy, the orbital coefficients and the density matrix are bit-identical at 1, 6 and 8 workers with the BLAS thread count fixed, so the J and K builder, DIIS and the eigen-solve hold) but it depends on the BLAS thread count: with `MKL_NUM_THREADS` 1 against 6 the energies differ by $3\times10^{-14}$ to $3\times10^{-13}$ hartree and the density-matrix elements by up to $6\times10^{-14}$ (ethane), $9\times10^{-13}$ (ethylene) and $8\times10^{-7}$ (benzene). The SCF stops when the largest orbital-gradient element is below $10^{-7}$, which leaves the density undetermined at about that level for a molecule with large degenerate sets, so the rounding of a threaded `dgemm` decides where it stops. The 15 critical points of ethane are the same for its two densities. A density from the native SCF carries this, whatever the number of AIM workers; the tests fix the BLAS at one thread. A solution is a deterministic internal kernel for the SCF (0.0.2.x), not a tighter stop, which would only make the noise smaller. The diagnostic force (`aim_diagnostic_force.c`) forms its compensated sums in the sink, in the order the sink is called, so it follows the sink: its basin forces and their sum are bit-identical at 1, 2, 4 and 8 threads for water (zero-flux route, 4.0 million points), and it is not an exception while the flow delivers from one worker. The legacy ray integrator (`aim_basin.c`) stores its results per line and adds them in line order, and is not an exception. Not audited for this property: the periodic and uniform-grid quadratures, the AOM, response and spin-coupling grids, and the crystal cell integrals.
5. **Principle 5 — Unforced Physical Honesty:**
   - Implementations always report raw unforced basin populations $N(Ω_A)$, raw closure residual $\sum_A N(Ω_A) - N$, raw per-atom regional Lagrangian $L(Ω_A) = K(Ω_A) - G(Ω_A)$, raw `BIE` energy closure $\sum_A E_{\mathrm{BIE}}(Ω_A) - E$, and raw Morse–Poincaré–Hopf alternating sums ($\chi(\mathbb{R}^3) = n - b + r - c = 1$ for isolated molecules; $\chi(\mathbb{T}^3) = n - b + r - c = 0$ on periodic 3-tori). Post-hoc rescaling or residual zeroing is strictly forbidden.
   - Each flow basin retains its regional cubature estimate and convergence flag. Molecular population, kinetic and interaction closure are independent global tests. Cancellation between regional errors can satisfy molecular closure while a basin remains unresolved. In HDF5 flow results, the historical dataset `radial_error_N` carries the combined radial and angular estimate for that basin and `n_unconverged_panels` records its convergence failure.
   - Scalar BIE output writes `/aim/basins/radial_error_E_estimate` and `/aim/basins/angular_error_E_estimate` in Hartree when both estimates are available for every written basin. `energy_error_estimates_present=1` identifies complete arrays, `energy_error_estimates_certified=0` identifies numerical estimates, and `energy_error_estimate_method="embedded_gauss_kronrod_difference"` records the method. Missing arrays mean unavailable. A stored zero is a numerical estimate.
   - **AOM-derived outputs are labelled approximate in 0.0.2.** The atomic overlap matrices, their populations, the localization
     $\lambda(A)$ and delocalization $\delta(A,B)$ indices, the AOM quadrupoles, $V_{\mathrm{xc}}(A,B)$, the ring indices built from
     them (`I_ring`, `MCI`, `PDI`, `E_arom`), the four-component $\lambda$ and $\delta$, the basin-resolved terms of $J(A,B)$ that are
     traced with the AOM and the AOM weights of the GASSCF active-space plan are integrals of an integrand that is discontinuous at
     the zero-flux surfaces, and this release has no error estimate for them (the adaptive quadrature with one is a 0.0.2.x item).
     Each says `approximate: no error estimate in 0.0.2` (`AIM_AOM_STATUS`, `aim_aom_status()`): in the summary lines of `aim run`,
     `inspect`, `convert`, `nmr-j` and `gasscf` (`AOM` and `AOM_STATUS`); in the JSON as an `approximation` object with one field per
     quantity group (`aom_matrices`, `localization`, `delocalization`, `xc_pairs`, `aromaticity`, `basin_lambda`,
     `four_component_aom`) and `lambda_loc_status` in `basins`; and in the `.aimh5` as the string attributes `status` and
     `quantity_group` of each such dataset (`aim_h5_read_aom_status` lists them; a run that did not compute the AOM has none).
     The label changes no number. Until there is an estimate the measured scatter is the bound (native RHF, default settings): between
     the quadrature tolerance settings $10^{-3}$, $10^{-4}$ and $10^{-5}$ of the same run (water, methane) a population changes by up to
     $1.5\times10^{-2}$ ($1.3\times10^{-2}$ on the symmetric grids), $\lambda(A)$ by up to $1.3\times10^{-2}$ and $\delta(A,B)$ by up to
     $1.7\times10^{-3}$; against `--symmetry off`, which tunes its own grid, the populations differ by $5.4\times10^{-4}$ (water),
     $1.5\times10^{-3}$ (ammonia) and $5.8\times10^{-3}$ (methane), $\lambda(A)$ by $5.8\times10^{-4}$, $1.6\times10^{-3}$ and
     $4.7\times10^{-3}$, and $\delta(A,B)$ by $3.6\times10^{-5}$ to $5.6\times10^{-4}$. On one grid the AOM with and without the
     symmetry reduction agree to $10^{-13}$, so the scatter is the quadrature's and not the symmetry's (`c_aom_status`).
   - The sum of the critical-point search is that of the points at or above its density floor. When the superlevel set $\rho \ge$ `rho_floor` is compact (the density is below `rho_floor` outside a box), with all of its critical points listed and none degenerate, the sum is the Euler characteristic of the region $\rho \ge$ `rho_floor`, which is $1$ when that region is a ball. A density with zero surfaces, as one orbital that a diffuse basis makes change sign far out, splits the region: H$_2^+$ in aug-cc-pVQZ has maxima of $5.5\times10^{-10}$ beyond a closed zero surface, the region $\rho \ge 10^{-10}$ is three balls and the sum is $3$ (a floor of $10^{-9}$ gives the molecule alone and $1$). `AIM_CPS_SEPARATE_REGIONS` (new in 1.11.0) says that no listed bond point joins all the listed maxima into one region, and `aim_cp_regions` numbers the regions by following rising paths from each listed bond point at or above the floor to the maxima; each path is followed for at most `4000` steps of at most `0.3` bohr, so a maximum more than about `1200` bohr along a path is not joined, in which case `AIM_CPS_SEPARATE_REGIONS` is set and `aim_cp_regions` returns `AIM_ERR_CONVERGE`. Separate regions may also mean that a bond point is missing, or that a path from one reached no listed maximum for another reason (the search also stops paths at its box): such a path joins nothing, and `aim_cp_regions` returns `AIM_ERR_CONVERGE` for it. The Wolfram native reference has no mirror of the search or of the regions.
   - The critical-point flag `local_test_passed` (flat and Wolfram forms likewise) reports a contraction test sampled at 27 points of a box. A positive input halfwidth is the initial trial size; it is halved until the sampled test passes or the coordinate-resolution floor is reached, and an input below that floor is raised to the floor. This is not an interval enclosure, not a proof and says nothing about completeness. No deprecated `certified` union member is kept on `aim_cp` (`local_test_passed` is the canonical field). `krawczyk_radius` is the estimated image radius, not the sampled box halfwidth; it is `-1` unless the test passed, and a refinement that does not converge returns `AIM_ERR_CONVERGE`.
6. **Principle 6 — Scale-Relative Conditioning and Analytical Cliff Regularizers:**
   - All numerical rank, Löwdin canonical-orthogonality, and Sylvester-inertia thresholds scale with the matrix spectral norm (`tol * s_max`, with an explicit zero-norm branch; never unit `Max[1.0, ...]` floors). Near physical singularities—point-Dirac Coulomb horizons ($\lambda_C = 1/c$), conical intersections (`SA-GASSCF` + Z-vector), and linear-molecule / spherical axes—analytical regularizers and singularity-free Maxwell–Hobson / quaternion representations are used.
7. **Principle 7 — Exact Telescopic `ℒ_chem -> ℒ_BO` Limit Recovery:**
   - Taking $c \to \infty$, nuclear masses $M_a \to \infty$, external fields $𝐄, 𝐁, 𝐀 \to 𝟎$, and unit-cell period $L \to \infty$ recovers clamped-nucleus Born–Oppenheimer AIM and local 3D punctured-Maxwell `BIE` continuously to machine precision.

---

## 3. Units, Fundamental Constants, Signs, & Punctured-Maxwell `BIE`

All equations, files, and APIs use **Gaussian Hartree atomic units**:

$$
\hbar = 1, \qquad m_e = 1, \qquad |e| = 1, \qquad 4\pi\varepsilon_0 = 1
$$

- Length is in **bohr** ($a_0$), energy in **hartree** ($\mathrm{Ha}$), charge in elementary charges ($|e|$), electric potential $\varphi$ in $\mathrm{Ha}/|e|$, electric field $𝐄$ in $\mathrm{Ha}/(|e|\,a_0)$, magnetic induction $𝐁$ in atomic magnetic-flux units ($\hbar/(|e|\,a_0^2) \approx 2.35051756758\times 10^5\;\mathrm{T}$), and speed of light $c = 1/\alpha = 137.035999084$ (CODATA 2018; configurable per relativistic wavefunction when stored in `<Relativistic Hamiltonian>`).
- Minimal coupling for an electron of charge $q_e = -1$: $\boldsymbol{\pi} = -i\nabla + 𝐀$, with $𝐀$ in $\hbar/(|e|\,a_0)$ and $𝐁 = \nabla\times𝐀$ in the unit above. Equations written with $\boldsymbol{\pi} = -i\nabla + 𝐀/c$ use the Gaussian $𝐀$ and $𝐁$, which are $c$ times these.
- **Poisson & Electric-Field Sign Convention:** For total charge density $\rho_{\mathrm{tot}}(𝐫) = \sum_C Z_C \delta(𝐫 - 𝐑_C) - \rho(𝐫)$,

$$
-\nabla^2 \varphi(𝐫) = 4\pi\,\rho_{\mathrm{tot}}(𝐫), \qquad 𝐄(𝐫) = -\nabla\varphi(𝐫), \qquad \nabla\cdot𝐄(𝐫) = 4\pi\,\rho_{\mathrm{tot}}(𝐫)
$$

  Thus $\varphi_e(𝐫) = -\int \rho(𝐫')/|𝐫 - 𝐫'|\,d^3𝐫' \le 0$ and $𝐄_e(𝐫) = -\nabla\varphi_e(𝐫)$, whereas positive cumulant/source modes $g_\nu(𝐫)$ use $\phi_\nu^+(𝐫) = \int g_\nu(𝐫')/|𝐫 - 𝐫'|\,d^3𝐫'$ and $𝐄_\nu(𝐫) = -\nabla\phi_\nu^+(𝐫)$.
- **Local 3D Punctured-Maxwell `BIE`:** With regular field $𝐄_{\mathrm{reg},A}(𝐫) = \sum_{B \neq A} 𝐄_B^{\mathrm{nuc}}(𝐫) + 𝐄_e(𝐫)$ inside punctured basin $Ω_A \setminus B_\varepsilon(𝐑_A)$,

$$
V_{\mathrm{BIE}}(Ω_A) = (8\pi)^{-1} \int_{Ω_A} \left[ 2\,𝐄_A^{\mathrm{nuc}}\cdot𝐄_{\mathrm{reg},A} + |𝐄_{\mathrm{reg},A}|^2 - \sum_{B \neq A} |𝐄_B^{\mathrm{nuc}}|^2 + \sum_\nu \lambda_\nu |𝐄_\nu|^2 \right] d^3𝐫
$$

  and $E_{\mathrm{BIE}}(Ω_A) = T(Ω_A) + V_{\mathrm{BIE}}(Ω_A)$ with outward basin normal $𝐧_A$ satisfying $V_{\mathrm{BIE}}(Ω_A) = V_{\mathrm{pot}}(Ω_A) - \Delta V_{\mathrm{surf}}(Ω_A)$ and $\sum_A E_{\mathrm{BIE}}(Ω_A) = E_{\mathrm{BO}}$ at all geometries.
  For an unforced non-nuclear attractor (`punctured_atom_A = -1`), $𝐄_A^{\mathrm{nuc}} = 0$, so $u_{\mathrm{cl}}(𝐫) = |𝐄_{\mathrm{tot}}(𝐫)|^2 - \sum_{c} |𝐄_c^{\mathrm{nuc}}(𝐫)|^2$ is smooth throughout $Ω_{\mathrm{NNA}}$ and $\sum_{B \in \mathrm{nuc} \cup \mathrm{NNA}} E_{\mathrm{BIE}}(Ω_B) = E_{\mathrm{BO}}$ holds without nuclear reassignment.
- **Kinetic & Regional Lagrangian Notation (`ℒ` vs `L`):** Calligraphic `ℒ` denotes a **3D spatial or 4D spacetime density** (`ℒ_BO`, `ℒ_chem`), while upright (roman) $\mathrm{L} = \int \text{ℒ}\,d^3𝐫$ denotes its **volume integral**, as AGENTS.md states. Specifically, $G(𝐫) = (1/2)\sum_i n_i |\boldsymbol{\pi}\psi_i(𝐫)|^2 \ge 0$, $K(𝐫) = (1/2)\sum_i n_i \operatorname{Re}[\psi_i^*(𝐫)\boldsymbol{\pi}^2\psi_i(𝐫)]$, and $ℒ(𝐫) = -(1/4)\nabla^2\rho(𝐫) = K(𝐫) - G(𝐫)$.
- **McWeeny RDM Normalization:** $\int \rho(𝐫)\,d^3𝐫 = N$, $\iint \rho_2(𝐫_1, 𝐫_2)\,d^3𝐫_1\,d^3𝐫_2 = N(N - 1)$, and $\rho_{\mathrm{xc}}(𝐫_1, 𝐫_2) = \rho_2(𝐫_1, 𝐫_2) - \rho(𝐫_1)\rho(𝐫_2) = \sum_\nu \lambda_\nu g_\nu(𝐫_1) g_\nu^*(𝐫_2)$, obeying $\lambda(A) + (1/2)\sum_{B \neq A}\delta(A, B) = N(Ω_A)$.

---

## 4. Basis Harmonics, Keith `1..84` Primitive Table, `.wfn` / `Wide-WFN`, & `AIM-WFX-3.0`

### 4.1 Preferred Real Spherical Harmonics vs. Unreduced Cartesian Shells

1. **Default Spherical Mode (`cart = 0`):** Real Maxwell–Hobson solid harmonics (`1s, 3p, 5d, 7f, 9g, 11h, 13i`, $2\ell + 1$ functions per shell) are preferred in all variational and AIM calculations because they eliminate radial $r^2 = x^2 + y^2 + z^2$ scalar contaminants inside $d, f, g, h, i$ shells (reducing overlap condition numbers $\kappa(S)$ by $20\times\text{--}100\times$ in tight-core Jensen `aug-pcJ-n` basis sets and preventing spurious diffuse $r^2 e^{-\alpha r^2}$ tail inflections).
   - $\ell = 0$ (`1s`): $(1)$
   - $\ell = 1$ (`3p`): $(x, y, z)$
   - $\ell = 2$ (`5d`): $m = (-2, -1, 0, +1, +2) \equiv (xy,\; yz,\; z^2 - (x^2+y^2)/2,\; xz,\; (x^2-y^2)/2)$
   - $\ell \ge 3$ (`7f, 9g, 11h, 13i`): real solid harmonics $r^\ell S_{\ell m}(𝐫)$ ordered in ascending $m = -\ell, -\ell+1, \dots, 0, \dots, +\ell$ (Schlegel–Frisch algebraic polynomial expansion; zero `acos`/`atan2` polar singularities).
2. **Cartesian Mode (`cart = 1`):** Supported everywhere for completeness and exact `.wfn` / `.wfx` primitive unfolding (`1s, 3p, 6d, 10f, 15g, 21h, 28i`, $(\ell+1)(\ell+2)/2$ functions per shell).

### 4.2 Canonical Keith `<Primitive Types>` Ordering (`1..84`, `s..i`) & High-Shell Switch

In `.wfn`, `Wide-WFN`, and `.wfx` files, unnormalized primitives $\chi_p(𝐫) = (x - X_A)^{\ell_x}(y - Y_A)^{\ell_y}(z - Z_A)^{\ell_z} \exp(-\alpha_p |𝐫 - 𝐑_A|^2)$ absorb primitive normalization into `<Molecular Orbital Primitive Coefficients>` and map integer `<Primitive Types>` to $(\ell_x, \ell_y, \ell_z)$ via Todd Keith's AIMAll standard (`1..56`), extended canonically through $i$-shells (`57..84`):

| Shell | $\ell$ | Count | Type IDs | Canonical $(\ell_x, \ell_y, \ell_z)$ Ordering Rule |
| :--- | :---: | :---: | :---: | :--- |
| `s` | $0$ | $1$ | `1` | `(0,0,0)` |
| `p` | $1$ | $3$ | `2..4` | `(1,0,0), (0,1,0), (0,0,1)` |
| `d` | $2$ | $6$ | `5..10` | Axis-first: `(2,0,0), (0,2,0), (0,0,2), (1,1,0), (1,0,1), (0,1,1)` |
| `f` | $3$ | $10$ | `11..20` | Axis-first: `(3,0,0), (0,3,0), (0,0,3), (2,1,0), (2,0,1), (0,2,1), (1,2,0), (1,0,2), (0,1,2), (1,1,1)` |
| `g` | $4$ | $15$ | `21..35` | Axis-first: `(4,0,0), (0,4,0), (0,0,4), (3,1,0), (3,0,1), (1,3,0), (0,3,1), (1,0,3), (0,1,3), (2,2,0), (2,0,2), (0,2,2), (2,1,1), (1,2,1), (1,1,2)` |
| `h` | $5$ | $21$ | `36..56` | **Keith reverse-lexicographic switch:** $\ell_x = 0\dots 5$, $\ell_y = 0\dots(5-\ell_x)$, $\ell_z = 5-\ell_x-\ell_y$, i.e. `(0,0,5), (0,1,4), ..., (5,0,0)` with `type = 36 + lx*(13 - lx)/2 + ly` |
| `i` | $6$ | $28$ | `57..84` | **Reverse-lexicographic continuation:** $\ell_x = 0\dots 6$, $\ell_y = 0\dots(6-\ell_x)$, $\ell_z = 6-\ell_x-\ell_y$, i.e. `(0,0,6), (0,1,5), ..., (6,0,0)` with `type = 57 + lx*(15 - lx)/2 + ly` |
| $\ell \ge 7$ | $\ge 7$ | $(\ell+1)(\ell+2)/2$ | `> 84` | Explicit `<Primitive Exponents Lx Ly Lz>` $3 \times N_{\mathrm{prim}}$ integer block (eliminating any ambiguity above `i` shells) |

The last row above applies dynamically up to `AIM_MAX_ANGULAR_MOMENTUM = 16` across occupied orbitals, `AIM-WFX-3.0`, `.aimh5`, and the integral/DF/MAD engines (`ints.max_angular_momentum`, `--max-l`). Classic and wide `.wfn` integer `TYPE ASSIGNMENTS` remain restricted to Keith types `1..84` ($\ell \le 6$).

- **Automatic Overlap Orthonormality & Third-Party Permutation Guard:** Because external quantum-chemistry packages (`Gaussian`, `ORCA`, `GAMESS`, `Molden`, `PySCF`) differ in Cartesian `f/g/h` ordering and axial vs off-diagonal primitive normalization when exporting `.wfn`/`.wfx`, `aim_wfn_load_file` computes the analytic primitive overlap matrix $S^{\mathrm{prim}}$ immediately upon load and checks $\varepsilon_{\mathrm{ovlp}} = \max_{p,q} |(C^{\mathrm{MO}}\,S^{\mathrm{prim}}\,C^{\mathrm{MO}\dagger})_{pq} - \delta_{pq}|$. If $\varepsilon_{\mathrm{ovlp}} > 10^{-6}$ and shells with $\ell \ge 3$ are present, the loader tests known third-party shell permutations (`lexicographic`, `Molden`, `ORCA` norm) and reports or repairs the exact mismatch transparently.

- **Scalar wavefunction loader scope:** `aim_wfn` loading returns `AIM_ERR_UNSUPPORTED` for a `.wfx` with four-component spinor blocks, which require both large and small components. Two-component spinor files load for the one-particle density and `G`. The exchange cumulant is $\lambda_{pq} = -(n_{p\alpha} n_{q\alpha} + n_{p\beta} n_{q\beta})$ of one determinant, computed only when the occupations, `<Molecular Orbital Spin Types>` and the alpha and beta electron counts fix it: closed shells, one unlabelled singly occupied orbital, or orbitals of known spin. Otherwise (fractional occupations without `<Active 2-RDMs>`, several singly occupied orbitals without spins as in an open-shell `.wfn`, unreadable `<Active 2-RDMs>`, spinor files other than spin-free closed shells or spin-free with readable `<Active 2-RDMs>`, spinor channel rows, orbitals not orthonormal within a spin to $10^{-3}$) the handle is `AIM_XC_UNAVAILABLE` and every BIE request returns `AIM_ERR_UNSUPPORTED`. One-electron states keep the exact cumulant $\lambda = -1$. The scalar loader treats labels `4C...`, `SF-DYALL` and `<Relativistic4cSpinorBlocks>` as four-component. In spin-free X2C files `G` and `E_BIE` use non-relativistic operators, so `E_BIE` is not the source energy.
- **Selected four-component density:** `aim_wfx_4c_density_load_state` selects a full complex Kramers 1-RDM by file-local ordinal and density-kind token. The distinct handle contracts that matrix with both large and small spinor coefficients to evaluate $J_e^0=\psi^\dagger\psi$ and its Cartesian gradient and Hessian. It supplies a `aim_density_source` for critical-point search. The handle reports native root and symmetry when the file provides matching COSCI provenance. Source energy and relativistic kinetic and pair observables require their own operators and data.
- **Four-component electronic energies.** The Dirac kinetic operator with the electronic rest energy subtracted is $c\boldsymbol{\alpha}\cdot\mathbf{p} + (\beta-I)c^2$. The second field of `<Relativistic Hamiltonian>` and the separate `<Speed of Light au>` tag both specify the finite, positive wavefunction speed. If both are present they must agree. With neither field, the conventional atomic-unit speed applies. AIMH5 records the operator name and speed separately under `/system`. In the DIRAC convention, Gaussian nuclear widths enter the electron–nuclear attraction. The nuclear pair term remains $Z_A Z_B/R_{AB}$ for distinct charge centers. For a supported four-component source, the basin `E_BIE` uses the declared Dirac–Coulomb, Dirac–Coulomb–Gaunt or Dirac–Coulomb–Breit operator, identified by `/aim/bie/4c_energy_operator`. The separately named expectations for these three operators can differ. Their comparison with a native energy requires matching one- and two-body Hamiltonians and state or functional. A host SCF may solve with fewer integral classes than the full operator: DIRAC's default four-component Hamiltonian keeps (LL|LL) and (LL|SS) but drops (SS|SS) and adds `LVCORR`, the classical repulsion $\sum_{A<B} q_A^S q_B^S/R_{AB}$ of tabulated small-component atomic charges, and `.INTFLG` can drop (LL|SS) as well. When the export carries the host operator record (Section 4.4), AIM evaluates that **native operator** as the primary basin energy: the Dirac–Coulomb pair energy splits exactly into the classes (LL|LL), (SS|SS) and (LL|SS) because the Coulomb interaction is diagonal in spinor components, so AIM keeps the classes the host kept (plus Gaunt when the host included it) and reports `LVCORR` as the separately named model channel `V_ss_model` (half of each pair term to each atom, labelled model-derived, never a density integral). The full DC, DCG and DCB expectations stay available under their own names. Without the record, or with a host model AIM cannot reproduce (Mulliken small-component charges, `ONECAP`), the native energy is unresolved and the basin energy partitions the labelled full operator. A Kohn–Sham determinant supplies no physical exchange-correlation pair density by itself. Effective two-component sources require picture-transformed operators for energy evaluation and can be analyzed for their density alone.
- **Completeness:** every block the loader reads must hold exactly the declared number of finite values and be closed; `.wfn` needs `END DATA`, extended `.wfx` needs `<End of WFX File>`, and the electron count must match `<Number of Electrons>` to $10^{-3}$; otherwise `AIM_ERR_PARSE`. An `<Active 2-RDMs>` section must have $n_{act}^4$ finite values, trace $N_{act}(N_{act}-1)$ (or half) to $10^{-6}$, and every other orbital at 0 or 2; otherwise the handle is unavailable. A writer that cannot store a handle's pair density says so (`<AIM Pair Density Unavailable>`, or a `AIM PAIR_DENSITY UNAVAILABLE` line after `END DATA`) and the loader withholds.

### 4.3 Classic `.wfn` and Arbitrary-Width Free-Form `Wide-WFN`

`AIM` reads and writes both:
1. **Classic AIMPAC / Gaussian `.wfn`:** Fixed-column records (`GAUSSIAN`, `CENTRE ASSIGNMENTS` `20I3`, `TYPE ASSIGNMENTS` `20I3`, `EXPONENTS` `5D14.7`, `MO` header + `5D15.8` coefficients, accepting `D`/`d`/`E`/`e` exponents).
2. **Free-Form `Wide-WFN` (`.wwfn` or `.wfn` beginning with `WIDE WFN` or whitespace-delimited counts):** Replaces fixed `I3`/`I5` Fortran columns (which overflow to `***` past `999` nuclei or `99999` primitives) with arbitrary-width whitespace-separated integers and full IEEE-754 `ES24.16` reals, supporting real coefficients, Keith types `1..84` and optional trailing `END DATA` extended blocks. WFX records imaginary coefficients, explicit Cartesian powers, and EDF core densities. Both writers require an exact nuclear or ghost atom center for each primitive and preserve distinct Gaussian exponents.

### 4.4 `AIM-WFX-3.0` Extended Tags

`AIM-WFX-3.0` is the common molecular wavefunction interchange format for the project. It retains the ordinary
WFX data described by Todd Keith and supports legacy `PGA-WFX-2.0` tags where the reader implements their
representation. The extensions below include schema proposals. Reader support and coverage by host and state
follow the evidence in [HOST_SYNC_SPEC.md](HOST_SYNC_SPEC.md).

In a scalar trajectory created by `aim_wfx_append_frame`, the shared WFX header
describes frame zero. An ordinary
`<Frame>` overlays its listed fields on that header. Supplying new real MO
coefficients also replaces the imaginary coefficients, which default to zero
when omitted. A frame carrying `<AIM Full Frame> 1 </AIM Full Frame>`
contains its own complete WFX record, including its orbital count, occupations
and electromagnetic data. Its optional fields take their standalone defaults.
`aim_wfx_append_frame` stores these records under
`<Time-Dependent Wavefunction Frames>`. Nuclear coordinates may move and
orbital populations may change. Nuclear charges, primitive center indices,
Cartesian powers and Gaussian exponents must match frame zero in order.

1. **Header & Contract:** `<AIM Extended WFX Version>` (`AIM-WFX-3.0 <Producer>`, backward-compatible with `<PGA Extended WFX Version> PGA-WFX-2.0`).
2. **Contracted / Uncontracted Basis Archive and High-Shell Basis:** the ordinary WFX primitive arrays remain the required, lossless unrolled representation. The scalar archive fields are `Record Count`, `Records`, `Primitive Offsets`, `Primitive Exponents`, and `Contraction Coefficients`, prefixed by `AIM Basis Shell`; when unrestricted alpha and beta shell schemes differ, use the stable `AIM Alpha Basis Shell` and `AIM Beta Basis Shell` prefixes for their respective archives. Four-component large and small sectors use those same suffixes with the `AIM Large Basis Shell` and `AIM Small Basis Shell` prefixes. An archive requires `<AIM Extended WFX Version>`. Each record is six integers: 1-based center, angular momentum $l$, Cartesian flag, zero-based native-shell group ID, primitive-normalization flag, and primitive count. Offsets have `n_records + 1` zero-based entries; exponents and coefficients have one value per record primitive. Separate contraction vectors belonging to one native shell repeat its group ID and must share center, $l$, representation, normalization flag, primitive count, and exponents. Uncontracted functions are records with one primitive. This metadata archives the producer's input scheme; the primitive WFX coefficients remain authoritative for the represented wavefunction. `<Primitive Exponents Lx Ly Lz>` and its small-component counterpart continue to carry explicit $(\ell_x,\ell_y,\ell_z)$ triples for $\ell \ge 5$.
3. **Symmetry & Group Projection:** `<Symmetry and Projection Group>` (point or space group name, Schoenflies/Hermann–Mauguin + Hall/IT number `1..230`, group order $|G|$, $3\times 3$ rotation-reflection matrices + fractional/Cartesian translations, and `C1_DESYMMETRIZED` vs `IRREDUCIBLE_WEDGE` storage flag).
4. **Multireference `KS/KR-SA-GASSCF(8)` & Coupled-State RDMs:**
   - `<Extended MO Count>` and `<Extended MO Primitive Coefficients>` (complete orthonormal active + virtual MO/NO basis);
   - `<GAS Subspace Specification>` ($N_{\mathrm{GAS}} \le 8$, inactive shells, min/max cumulative electron bounds per GAS subspace) and `<KR-SA-GASSCF Convergence>`;
   - `<State Ensemble Metadata>` ($N_{\mathrm{roots}}$, spin/Kramers irrep, ensemble weight $w_I$, total energy $E_I$, state label);
   - `<State Specific 1-RDMs>` (`CI_UNRELAXED` for expectation values and `ZVEC_RELAXED` Lagrange-multiplier response 1-RDMs for analytic gradients and relaxed dipoles);
   - `<Transition 1-RDMs>` ($\gamma^{I \leftarrow J}$ for state-interaction transition moments and laser control) and `<Nonadiabatic Derivative Couplings>` ($\langle \Psi_I | \partial/\partial 𝐑_A | \Psi_J \rangle$);
   - `<Active Space 2-RDM>` and `<Cumulant Modes>` (exact pair density $\Gamma_{pqrs}$ and spectral modes $(\lambda_\nu, M_\nu)$ for correlated 3D `BIE` and delocalization indices).
   - For supported scalar and two-component files, `aim_wfn_load_wfx_state` selects a unique `<RDM Block>` by its positive WFX ordinal and `CI_UNRELAXED` or `ZVEC_RELAXED` kind. `aim_wfn_get_wfx_state` reports the block that supplied the loaded 1-RDM. The ordinal is local to the WFX file. A verified result records the solver's root and symmetry through the producer's native state record and the WFX digest.
   - With a selected expectation 1-RDM, the loader accepts active pair data when the `<2RDM Block>` ordinal agrees. A multi-electron response 1-RDM leaves pair-density observables unavailable. The ordinary loader uses the first `ZVEC_RELAXED` block when present and otherwise the first `CI_UNRELAXED` block.
5. **Native host operator and energy manifest (DIRAC, 0.0.2):** inside the relativistic block, `<AIM Two-Electron Integral Classes>` (four 0/1 flags: LL, SL, SS, Gaunt of the final SCF iteration), `<AIM Small-Small Model>` (`NONE`, `LVCORR_TABULATED`, `LVCORR_MULLIKEN` or `ONECAP`), `<AIM Small-Small Model Energy Hartree>` (the host value) and `<AIM Small Component Atomic Charges>` (one per nucleus, WFX order; tabulated model only). At top level, `<AIM Native Energy Terms>` lists the host's complete decomposition of its total for one state: a `STATE` line, an `IDENTITY` line stating how the terms sum, then `name value` lines (DIRAC: `total`, `nuclear_repulsion`, `one_electron`, `two_electron`, `exchange_correlation`, `fde_embedding_shift`, `solvent`, `pcm`, `pe_total`, `pe_electronic`, `small_small_model`). A producer writes the manifest only when its total equals the exported state's energy. `aim verify --audit` compares AIM's analytic molecular terms with `one_electron`, `nuclear_repulsion`, `two_electron` and `small_small_model` term by term (residual limit 1e-6 hartree); a nonzero host term AIM does not evaluate, or a host name it does not know, leaves the comparison unresolved and names the term.
5a. **Declared SCF density convergence (0.0.2):** the optional top-level `<AIM SCF Density Convergence>` holds one positive finite number, the bound the producer declares on the error of its converged density (its density-gradient convergence criterion; the native `aim_wfn_from_geometry` SCF declares `1e-7`). A host that declares none writes none. The loader reads it into the wavefunction (`scf_conv`), `aim_wfx_to_h5` stores it as `/system/scf_density_convergence` (0 when undeclared), and the symmetry certificate of the run is held to ten times it when that exceeds `sym.state_tol` (Principle 1); a WFX written back from an AIM-H5 carries it again. It does not weaken any other tolerance and is reported in `/aim/symmetry`.
6. **Relativistic 4-Component Dirac & 2-Component `X2C` Blocks:**
   - `<Relativistic 4c and X2C Spinor Blocks>` containing `<Relativistic Hamiltonian>` (`4C_DC`, `4C_DCB`, `4C_DCG`, `X2C`, `LEVY_LEBLOND`, and $c_{\mathrm{au}}$), `<Nuclear Charge Distribution>` (`POINT` or Visscher–Dyall `GAUSSIAN`) and `<Nuclear Gaussian Exponents>` ($\zeta_A$ in bohr$^{-2}$), `<Small Component Primitive Count/Centers/Types/Exponents>`, `<Kramers Symmetry Mode>` (`KR` or `KU`), `<Kramers Spinor Quaternion Coefficients>` (`Q0 Q1 Q2 Q3` without complex numbers), `<Kramers State Specific Spinor 1-RDMs>` (`<KRDM Block>` `CI_UNRELAXED` & `ZVEC_RELAXED`), `<Kramers Transition Spinor 1-RDMs>` (`<KTDM Block>`), `<Kramers State Specific Active 2-RDMs>` (`<K2RDM Block>`), and `<Relativistic Density Invariants Summary>` ($\int \psi^\dagger\psi$, $\int \bar{\psi}\psi$, $\rho_L$, $\rho_S$).
7. **External & Quantized Electromagnetic Fields:**
   - `<External Electromagnetic Fields>` specifying static electric field $𝐄_0$, static magnetic induction $𝐁_0$, gauge origin $𝐑_G$ / London GIAO phase flag, time-dependent pulse envelope parameters $(\omega, 𝐄_{\mathrm{amp}}, \phi_{\mathrm{CEP}}, \tau)$, excluded Aharonov–Bohm flux-line axis & $\Phi/\Phi_0$, and cavity QED mode $(\omega_{\mathrm{cav}}, \boldsymbol{\lambda}_{\mathrm{cav}}, n_{\mathrm{photon}})$.
8. **Non-Born–Oppenheimer Rovibronic Multi-Species Quantum Matter:**
   - `<Non-BO Quantum Species>` listing every quantum nuclear species ($a = 1 \dots N_{\mathrm{sp}}$: isotope symbol, mass $M_a/m_e$, charge $Z_a$, spin $I_a$, boson/fermion statistics, basis centers/types/exponents, intraspecies 1-RDM $\Gamma_a$, and electron–nuclear correlation 2-RDM $\Gamma_{ea}$ for full rovibronic `HD`, `H₂`, `HD⁺`, and muonic systems).
9. **ECPs, `<EDF>` Core Electron Densities, PAW, & Muffin-Tin Reconstruction:**
   - Standard AIMAll `<Number of EDF Primitives>`, `<EDF Primitive Centers/Types/Exponents/Coefficients>` for inner-shell electron density restoration, plus `<Pseudopotential and Core Reconstruction>` (`SEMILOCAL_ECP`, `PAW_AUGMENTATION`, or `MUFFIN_TIN_SPHERE` with $Z_{\mathrm{core},A}$, $R_{\mathrm{MT},A}$, and radial all-electron minus pseudo grids) so topological `(3,-3)` nuclear attractors and punctured-Maxwell core fields remain intact.
10. **Periodic Solids, Surfaces, & Monkhorst–Pack / Plane-Wave Wavefunctions:**
   - `<Periodic Lattice and Reciprocal Grid>`: periodicity dimension $d \in \{0,1,2,3\}$ (`0` molecule, `1` polymer/wire, `2` slab/interface, `3` bulk crystal), Bravais lattice code (`cP, cI, cF, hP, hR, tP, tI, oP, oC, oI, oF, mP, mC, aP`), space group `1..230`, primitive lattice vectors $𝐚_1, 𝐚_2, 𝐚_3$ in bohr, Monkhorst–Pack mesh $(N_1, N_2, N_3)$ and shift $(s_1, s_2, s_3)$, irreducible $𝐤$-points $(𝐤_j, w_j)$, Bloch crystal-orbital coefficients (or plane-wave cutoff $E_{\mathrm{cut}}$ + reciprocal $𝐆$-vectors), and Ewald convergence parameter $\eta_{\mathrm{Ewald}}$ for conditional neutral-cell Coulomb sums.

### 4.5 Jets of the Basis Functions (`aim_eval_ao_jet`)

`ao_out[comp * nao + mu]` for `comp < AIM_AO_JET_NCOMP(d)` at derivative order $d = 0 \dots 64$ (`AIM_AO_JET_MAX_ORDER`, with `AIM_AO_JET_NCOMP(64) = 47905` and CLI/parameter cap `jet.max_order` / `--jet-max-order` defaulting to `64` over `[2, 64]`). Components are ordered by total order, then by the power of $\partial/\partial x$ descending, then of $\partial/\partial y$ descending:

`value; x, y, z; xx, xy, xz, yy, yz, zz; xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz; ...`

so that $\partial_x^{l_x} \partial_y^{l_y} \partial_z^{l_z}$ is component `AIM_AO_JET_INDEX(lx, ly, lz)` $= n(n+1)(n+2)/6 + (l_y+l_z)(l_y+l_z+1)/2 + l_z$ with $n = l_x+l_y+l_z$. Orders 0 to 2 are computed by the same expressions whatever order is asked for (the same bits under the floating-point model of Section 4.6). Orders 3 to `AIM_AO_JET_MAX_ORDER` (`64`, raised from `6` in `0.0.2`) take, per axis, Leibniz's rule over $x^k$ and the derivatives of the Gaussian, $g_0 = e^{-\alpha x^2}$, $g_1 = -2\alpha x\, g_0$, $g_{m+1} = -2\alpha\,(x\, g_m + m\, g_{m-1})$, using stack scratch up to `AIM_AO_JET_STACK_ORDER` (`6`) and overflow-checked heap workspaces for higher orders. The function makes no precision judgment. The Wolfram native reference mirrors orders 0 to 2 only: `aimEvalAOJet`, `aimEvalDensityPoint` and `aimEvalDensityBatch` return a `Failure["DerivativeOrder"]` for any other order.

Wavefunction constructors and loaders may build an immutable map from primitive terms to groups with byte-identical center coordinates and exponent. A point evaluation computes the Gaussian value, or its derivative recurrence for orders 3 to 64, once per group and reuses it across all Cartesian components. It still accumulates terms in each AO's original order, preserving the direct traversal's result bits. The map does not change AO slices, contractions, or WFX coefficients; if map or point-cache allocation fails, evaluation uses direct term traversal.

### 4.6 Judged Density Derivatives (`aim_eval_density_jet`)

At one point, for a molecular or two-component handle: the density $\rho = \sum_i n_i |\psi_i|^2$ with its `<EDF>` core densities, and its derivatives to order $d = 0 \dots 64$ (`AIM_AO_JET_MAX_ORDER`, bounded at runtime by `jet.max_order` when invoked through configured contexts) in the component order of Section 4.5. Orders 0 to 2 are the bits of `aim_eval_density_batch`, which makes no judgment and cannot see cancellation across orbital coefficients (a `.wfn` or `.wfx` density can lose every digit there). Like that function, it leaves out orbitals whose occupation is exactly zero, which add nothing, from the value and from the bound alike. Periodic handles have no such function.

**Floating-point model.** The identities of bits (orders 0 to 2 as the batch; every order, and its bit in `imprecise_out`, the same whatever order is asked) need floating point evaluated expression by expression: ISO mode (`-std=c17`) with contraction off or within expressions, as gcc `-std=c17` and clang do by default. A build that contracts across statements, such as gcc in gnu17 mode with `-march=native` (where `-ffp-contract=fast` is the default), can give values that depend on the order asked for: compile the library or its hosted copy with `-ffp-contract=off`. icx defaults to `-fp-model=fast`, which also reassociates; the library's sources set `#pragma float_control(precise, on)` under icx, so the single-file copy is precise at a host's default flags too, and the CMake build passes `-fp-model=precise` as well.

**Bound.** With $u = $ `DBL_EPSILON`$/2$:

1. A basis-function derivative of total order $n$: each term of weight $w$, exponent $\alpha$, powers of sum $l$ and distance $d$ from its center is charged $u\,|w|\,b\,(4\alpha d^2 + 5n + 2l + 40)$, $b$ the product of its three one-dimensional factors with every term taken in absolute value, and each addition over terms $u\,|\text{partial sum}|$.
2. An orbital derivative, from the basis-function bounds $\epsilon_\mu$ and values $v_\mu$: $\delta = \sum_\mu |C_\mu| \epsilon_\mu + u \sum_\mu (|C_\mu v_\mu| + |\text{partial sum}|)$.
3. The product rule $D_a = \sum_i n_i s_{i,a}$, $s_{i,a} = \sum_{b \le a} \binom{a}{b} \psi_{i,b}\, \psi_{i,a-b}$:
$$E_a = \sum_i |n_i| \sum_{b \le a} \binom{a}{b} \big[ \delta_b (|\psi_{a-b}| + \delta_{a-b}) + |\psi_b|\, \delta_{a-b} \big] + u \sum_i |n_i| \sum_{b \le a} \Big( 2 \binom{a}{b} |\psi_b \psi_{a-b}| + |\text{partial } s_{i,a}| \Big) + u \sum_i \big( |n_i s_{i,a}| + |\text{partial } D_a| \big)$$
and each core-density term adds its charge of item 1 and $u\,|\text{partial } D_a|$.

$E_a$ bounds $|D_a - \text{exact}|$ to first order in $u$, for IEEE double rounded to nearest, libm `exp` and `pow` within 1 ulp, and the stored weights, exponents, coefficients, occupations, centers and coordinates taken as exact; fused multiply-adds only remove roundings. It is conservative and can mark an order whose digits are kept. **Underflow is not in $E_a$.** A term whose exponential, or the product of the three, underflows is wrong by less than $10^{-250}$ while $|w|\,P < 2\times10^{57}$, $P$ its polynomial factors with the exponential set to 1 (the independent review found $|\text{error}| \le u B + 10^{-250}$ for normalized shells to $\alpha = 10^{10}$ and $l = 6$, weights to $2.8\times10^{38}$); through the contraction and the product rule it reaches the density multiplied by about $2 \sum_i |n_i \psi_i| \sum_\mu |C_{i\mu}|$. A term with $\alpha d^2 > 2000$ is below the double range and is left out.

**Estimate.** `estimate_out` takes the same sums with $\alpha d^2 + 2$ in place of the factor of item 1 and without the $\delta\,\delta$ product. It is **not a bound**: basis-function errors exceed it by up to 3.30 times (the independent review; 3.29 in its re-check), and density errors by up to 2.28 (the review of this function, random shells to $l = 6$; 2.01 on its test files).

**Criterion.** The size of order $n$ is the Frobenius norm of its derivative tensor, $T_n = \sqrt{\sum_{|a| = n} \frac{n!}{a_x!\,a_y!\,a_z!} D_a^2}$. Order $n$ is **imprecise** when some derivative of order $n$ or its bound is not finite, or some $E_a$ exceeds both $\sqrt{\text{DBL\_EPSILON}}\, J_n$ and $10^{-250}$ (`AIM_DENSITY_JET_FLOOR`). The size judged against is $J_n = T_n$, except for an order that **vanishes as a whole**, $T_n \le \lVert E_n \rVert$ (the same norm of its bounds, which every order that is exactly zero satisfies): then $J_n = \max(T_n,\, T_m \ell^{\,m-n})$ over the higher orders $m \le 64$ (`AIM_AO_JET_MAX_ORDER`) that are not imprecise against their own size, $\ell = 10^{-3}$ bohr (`AIM_DENSITY_JET_LENGTH`). So the exact zeros at a critical point, an inversion center or a node pass, and so do components that symmetry zeroes while others of their order do not vanish; an order that is resolvably not zero is judged against itself, so beside a critical point, where the gradient is small but real, it can be imprecise. Order 64 has no higher order. The higher orders are evaluated whenever an order needs them, so a bit does not depend on the order asked for. In an order not marked, every error is at most $\max(\sqrt{\text{DBL\_EPSILON}}\, J_n,\, 10^{-250})$, underflow apart.

**Status.** `AIM_OK`, or `AIM_ERR_PRECISION` ($-9$) with every output written when some order up to $d$ is imprecise; `imprecise_out` sets bit `n` for orders `0..29` and saturates orders `n >= 30` into bit `30` (to stay within portable 32-bit masks), while `aim_eval_density_jet` returns `AIM_ERR_PRECISION` whenever any requested order fails precision against `bound_out`.

---

### 4.7 Verifying the native state across producers

An exporter uses the same primitive ordering, atomic units, normalization and field semantics for every supported
state. Keep the version and producer in the extension header. Preserve the role of each field in the supported
state records, including the native root or ensemble, spin and symmetry, orbital order, and relaxation convention.
Keep richer solver-specific provenance with the native checkpoint and the digest-bound `aim.result.v1` JSON and
HDF5. Conformance is checked on the exported density and the reader path used for the claimed observable.

The legacy scalar block can carry a projected component of a spinor state. Full four-component $J_e^0$ requires
the supported spinor representation of that same state, including both large and small components. Select and
validate the state-specific 1-RDM when it defines the field. Keep a transition density or response derivative
labeled with its perturbation and state indices, and keep the matching 2-RDM for correlated pair observables.
If the requested state's representation is unavailable or fails verification, record that export as unresolved.

For a shared WFX regression, retain the native state and compare the exported field to independently reconstructed
native values with the electron count, density convention, and pointwise errors recorded. Use the linked evidence
to prove exact occupied-density identity for any reused export. A periodic producer whose native density depends
on Bloch orbitals, plane waves, or an augmented basis can keep the native field or a labeled grid and bind it to
the same result provenance. Record sampling, k-point weights and core treatment for that field.

### 4.8 AIM HDF5 Format (`aim_h5 v1.0`, Default `.h5`, `.aimh5` Permitted)

The canonical binary storage format of `AIM` is the **AIM HDF5 format** (shortname **`aim_h5 v1.0`**; default file extension **`.h5`** when no host-program `.h5` file is present, with **`.aimh5`** explicitly intended not to collide with native `<job>.h5` checkpoints or archives produced by a host quantum-chemistry program itself; root HDF5 attributes `format="aim_h5"`, `format_name="AIM HDF5"`, `format_version="1.0.0"`, `units="hartree_atomic_units"`, `index_base=0`), designed for compact, bit-exact, zero-based hierarchical storage across relativistic, correlated, and multicomponent quantum-chemistry packages while preserving 1-to-1 interoperability with `.wfx` / `AIM-WFX-3.0`:

1. **Zero-Based Indexing & Units:** All `center_index`, orbital, spinor, active-space, and frame indices inside AIM HDF5 datasets are **0-based** (`int32` / `int64`), and all physical quantities use Gaussian Hartree atomic units (`CONVENTIONS.md` Section 3).
2. **Optional-Dependency Binary Codec, `libver` Bounds, & Thread-Safe Serialized HDF5 I/O:** `AIM` enables HDF5 automatically when `libhdf5` is available (`AIM_ENABLE_HDF5=ON`, defining `AIM_HAVE_HDF5=1` privately in library sources). Public headers (`include/aim.h`, `include/aim/*.h`) never include `<hdf5.h>`. All AIM HDF5 file creation/open uses explicit HDF5 format bounds (`H5Pset_libver_bounds`, default `V110..V110`, configurable via `aim_h5_set_libver`), tracked creation-order indices, and a process-wide recursive mutex (`aim_h5_io_lock`/`unlock`, never held across parallel compute kernels) so one thread accesses `libhdf5` at a time. Builds without HDF5 compile identically and return `AIM_ERR_UNSUPPORTED` when attempting to read/write AIM HDF5 files, falling back cleanly to `.wfx`, `.wfn`, or structured text.
3. **Fourteen Per-Molecule Groups & Multi-Molecule Project Containers (`/project` + `/molecules/<mol_id>`):** An AIM HDF5 file may store either a standalone single molecule at root (`/`) or a multi-molecule project (`/project` + `/molecules/<mol_id>/...`, addressed cleanly via `"file.h5#mol_id"` or `"file.aimh5#mol_id"` or explicit project APIs). Each molecule contains 14 canonical groups:
   1. `/geometry`, `/system`, `/basis`, `/orbitals`, `/rdm`, `/fields`, `/multicomponent`, `/integrals`,
   9. `/approx_density` ("cartoon" `aim_multipole_approx_density` Becke solid-harmonic radial cubic-spline surrogate: `centers_bohr`, `n_nodes`, `t_offsets`, `t_nodes`, `spline_coeffs`, `tail_kappa`, plus optional `cartoon_cps/`, superlevel `persistence/` merge tree, and `gaussian_df/` optionally archiving the Two-Tier Gaussian DF coefficients — Coulomb-Maxwell, $H^1$-Sobolev, spectrally compressed $W^{\mathrm{xc}}$ / Gaunt–Breit eigenmodes, Tier-2 whitened PSD 1-RDM factors, and Cauchy–Schwarz / validation error receipts for standalone `df_only` viewer/WASM loading). The version 1 `t_offsets` dataset and `n_total_nodes` attribute use signed 32-bit integers, so the writer checks their range even when AIM uses 64-bit internal offsets.
   10. `/aim` (self-contained calculation project container holding `status`, `eval_mode` as `"exact"`, `"df_polish"`, or `"df_only"`, `research_grade` `1`/`0`, `engine_version`, `wall_time_sec`, `has_topology`, `has_basins`, `has_bie`, `has_debug`, `has_result_v1`, plus subgroups `topology/`, `basins/`, `bie/`, `debug/{traced_paths,cp_search,basin_integration}`, `contours/`, `arrays/`, `result_v1/`),
   11. `/metadata`, 12. `/trajectory`, 13. `/response`, 14. `/wfx_passthrough`.
   *(See details for groups 1–8 below:)*
   1. `/geometry` (`n_atoms`, `atomic_numbers`, `nuclear_charges`, `coordinates_bohr`, optional `nuclear_gaussian_exponents`, `nuclear_velocities_au`, `real_*` for ghost/BQ separation).
   2. `/system` (`net_charge`, `n_electrons`, `n_alpha_electrons`, `n_beta_electrons`, `multiplicity`, `energy_hartree`, `virial_ratio`, `keywords`, `model`, `is_four_component`, `is_spinor`, `is_spin_free`, `c_au`, `xc_tier`, `xc_trunc_residual`, `horizon_lambda_c`, `pair_density_unavailable`, `no_exchange`, and from a host operator record `two_electron_integral_classes` [4], `small_small_model`, `small_small_model_energy_hartree`, `small_component_atomic_charges` [n_atoms], plus the manifest group `native_energy_terms/{state,identity,names,values_hartree}`).
      A system-level `multiplicity` value of `0` means unresolved or unavailable. Producers must omit the positive-only WFX `<Electronic Spin Multiplicity>` field in that case; the state catalog's `has_multiplicity` flag is authoritative for each state.
   3. `/basis` with dual basis representation per electronic/auxiliary sector (`electronic_scalar`, or `electronic_large` + `electronic_small` for 4c/X2C, plus optional `edf` and `auxiliary_density`):
      - `unrolled_primitives` (**required** in `v1.0`: `n_primitives`, 0-based `center_index` `[N_p]`, explicit 1D `lx` `[N_p]`, `ly` `[N_p]`, `lz` `[N_p]`, and `exponents` `[N_p]`, plus `coefficients` `[N_edf]` for `edf`; **no** Keith integer type codes or 2D `lmn` arrays inside `.aimh5`, so high-$\ell$ Keith ordering is unfurled strictly at `.wfx` import/export boundaries), consumed directly by existing GTO/Hermite kernels;
      - `contracted_shells` (**optional** in `v1.0`, under each scalar, large, or small sector group): `n_shell_records`, `n_primitives`, 0-based `center_index`, `angular_momentum`, `is_cartesian`, `group_index`, `coefficients_are_normalized`, `primitive_offsets`, `exponents`, and `contraction_coefficients`. A shell record is one contraction vector; repeated `group_index` values retain native multi-contraction grouping. This is populated by contracted hosts (e.g., DIRAC `/input/aobasis/{3,4}`) and is independent of the required `unrolled_primitives` representation. The same optional group may occur under `/multicomponent/species_<k>`; there, `center_index` is 0-based within that species' `coordinates_bohr`. When unrestricted alpha and beta shell schemes differ, their stable basis IDs and archive paths are `/basis/electronic_alpha/contracted_shells` and `/basis/electronic_beta/contracted_shells`; the legacy unrolled electronic primitive representation remains under `/basis/electronic_scalar/unrolled_primitives`.
   4. `/orbitals` (scalar/2c `mo_count`, `occupations`, `energies_hartree`, `spin_types`, `prim_coeffs_re`, optional `prim_coeffs_im`, `extended_*`; 4c `n_spinors`, `n_kramers_pairs`, `spinor_basis/` with `pair_index`, `kramers_partner`, `energies_hartree`, `occupations`, `shell_class`, `large_alpha_beta_re_im`, `small_alpha_beta_re_im`, optional `kramers_quaternion/`).
   5. `/rdm` (`state_catalog`, `state_ensemble`, `state_specific_1rdm`, `active_2rdm`, `kramers_1rdm`, `kramers_transition_1rdm`, `kramers_active_2rdm`, generic species-labelled `tensors/`, and solver provenance subgroups).
   6. `/fields` (static/time-dependent external E/B/A fields, gauge origin, London GIAO flag, time step/frame, `pulse_modes`, `freq_response_1rdm`, `freq_response_2rdm`, and optional isolated `/fields/uniform_grid` carrying `mesh`, `origin_bohr`, row-major step matrix `axes_bohr`, `rho_grid`, `nelec`, and `nelec_source_reported` evaluated via clamped $C^2$ cubic B-splines preserving the exact 3D trapezoidal box integral).
   7. `/multicomponent` (`<Non-BO Quantum Species>`: `coordinate_frame`, `rdm_norm`, `n_species`, `species_<k>` using explicit 1D `lx`, `ly`, `lz`, `coordinates_bohr`, `exponents`, optional native `contracted_shells`; all RDM ranks link to species and basis IDs under `/rdm/tensors/`).
   8. `/integrals` (`has_integrals`, `basis_space`, `n_basis`, `eri_notation="chemist_pq_rs"`, optional `core_energy_hartree`, `provider`, plus subgroups `one_electron/` for `overlap`, `kinetic`, `nuclear_attraction`, `ecp`, `core_hamiltonian`, `fock`, `multipole_origin_bohr`, `dipole`, `quadrupole`, `linear_momentum`, `angular_momentum`; `two_electron/` supporting `"dense"`, 0-based `"sparse_coo"` (`symmetry_fold` `1` or `8`), `"cholesky_df"`, and optional `gaunt/` & `breit/`; `relativistic/` for `overlap_large`, `overlap_small`, `linear_momentum_ls`, X2C matrices; and `atomic_overlap/` for basin AOMs).
   9. `/aim` (self-contained calculation project container holding `status`, `eval_mode`, `research_grade`, `engine_version`, `wall_time_sec`, `has_topology`, `has_basins`, `has_bie`, `has_result_v1`, plus subgroups `topology/` for CPs, Hessian eigenvalues & Poincaré–Hopf report; `basins/` for per-atom properties & adaptive error tables; `bie/` for scalar and 4c DC/DCG/DCB `e_intra`, `e_inter_matrix`, Gaunt/Breit channels & closure reports, and the native host operator: per-row `4c_V_ee_coulomb_{ll,ss}_{hartree,xc}`, `4c_V_ee_coulomb_ls_total`, `4c_V_ee_native`, `4c_V_ss_model_half`, `4c_E_native`, the pair matrix `4c_V_ss_model_pairs` with `4c_V_ss_model_label`, and `4c_native_{status,reason,operator,classes,ss_model,state_matches,unevaluated,term_aim,term_host,minus_host}`, `4c_basin_energy_operator` (`NATIVE` when `/aim/basins/E_BIE` partitions the native operator, else `FULL`), `4c_sum_{V_ee_native,V_ss_model,E_native}`, `4c_ref_{V_ee_coulomb_ll,V_ee_coulomb_ss,V_ee_native,E_native}`, `4c_closure_residual_E_native`, `4c_host_{ss_model_energy,native_total}`; optional `contours/`, `arrays/`, and `result_v1/` for embedded `aim.result.v1` manifests; the AOM-derived datasets `localization/*`, `aromaticity/`, `basins/lambda_loc`, `bie/4c_lambda_loc`, `bie/4c_delta_ab` and `/integrals/atomic_overlap` carry the string attributes `status` (`approximate: no error estimate in 0.0.2`) and `quantity_group`, Principle 5).
   10. `/metadata` (`producer`, host package/version, timestamps, checksums).
   11. `/trajectory` (optional multi-frame time-series snapshots). On WFX trajectory import the canonical molecule groups contain frame zero. `wfx_frame_count` is zero for a standalone WFX and includes frame zero for an explicit trajectory. Each `frame_<i>_wfx` byte dataset for zero-based indices `0 <= i < wfx_frame_count` holds a standalone WFX snapshot with the source frame’s geometry, orbitals, and optional fields. A sibling `frame_<20-digit ordinal>/rdm` group preserves that frame’s structured state, basis-map, tensor, and coverage catalog; top-level `/rdm` remains the frame-zero view used by existing consumers. WFX trajectory re-export keeps each catalog inside its own full frame and places a document-level first-frame archive inside frame zero only when that frame has no catalog. Re-export uses these records independently of the optional audit passthrough. Older files without these records can recover subsequent frames from a retained WFX archive.
   12. `/response` (optional linear/magnetic response tensors and relativistic density invariants).
   13. `/wfx_passthrough` (optional UTF-8 raw byte preservation for vendor-specific extension tags).
   Periodic density imports store an electron count under `/periodic/nelec` and its provenance under `/periodic/nelec_source_reported`. A value of 1 identifies an electron count supplied by the producer. A value of 0 identifies a count inferred from the cell integral. Unmarked historical totals have unknown provenance unless the archive also records both spin populations. Only independently supplied counts can verify population closure. The optional molecular `/system/energy_hartree` is the producer total. Energy comparisons require matching Hamiltonians and states.
   In a WFX `<AIM Results Summary>`, the optional `spinor_basins` flag records which integrator generated the basin table. The optional `4c_energy_operator` records the Hamiltonian used for its BIE energy as `4C-DC`, `4C-DCG` or `4C-DCB`. These keys preserve the HDF5 `/aim/debug/basin_integration/is_four_component` flag and `/aim/bie/4c_energy_operator` label. The `lambda_loc` column of the `<AIM Atomic Basins>` rows and of the `<AIM BIE 4c Atoms>` rows, and the `<AIM BIE 4c Delta AB>` block, are built from the atomic overlap matrices, so wherever the AOM was computed they carry the approximate status of the run, `approximate: no error estimate in 0.0.2`, for which these blocks have no field and which the file records as the `status` attribute of `/aim/basins/lambda_loc`, `/aim/bie/4c_lambda_loc` and `/aim/bie/4c_delta_ab` and the JSON as its `approximation` object (Principle 5).
4. **Magic-Byte Auto-Detection & Lossless Conversion:** Loaders inspect the 8-byte HDF5 signature (`\x89HDF\r\n\x1a\n`); `aim_wfn_load_file` reports `AIM_FMT_H5`, and `aim_wfx_to_h5` / `aim_h5_to_wfx` convert losslessly to IEEE-754 double precision (`max |Δρ| < 1e-13`).
5. **CLI Flag Synonyms, Extension Dictation, & Host `.h5` Non-Collision Guard:** CLI tools accept `--h5`, `--aim_h5` (and `--aim-h5`), and `--aimh5` alongside `--wfx`; when no explicit output path is supplied, the flag dictates the output file extension (`--h5` selects `.h5`, while `--aimh5` and `--aim_h5` select `.aimh5` so AIM HDF5 containers do not collide with native `.h5` files produced by a host quantum-chemistry program). In addition, `aim run` refuses to overwrite any existing non-`aim_h5` `.h5` file and automatically falls back to `<stem>.aimh5` when no explicit HDF5 flag is given and `<stem>.h5` already exists as a foreign host file.

### 4.9 State-Resolvable, Species-Labelled Reduced Density Matrices

The RDM interchange model preserves the source state's complete reduced-density hierarchy when the producer supplies it. For an ordered particle tuple $(s_1,\ldots,s_k)$, the canonical tensor is
\[
\Gamma^{(k)}_{p_1\ldots p_k,q_1\ldots q_k}
= \langle a^\dagger_{s_1p_1}\cdots a^\dagger_{s_kp_k}
   a_{s_kq_k}\cdots a_{s_1q_1}\rangle,
\]
with C row-major axes `(p_1, ..., p_k, q_1, ..., q_k)`. Store bra and ket dimensions and basis IDs separately; expectation tensors normally match, while transition tensors can use different bra/ket bases and dimensions. `species_by_axis[0..2k-1]` identifies the species on each tensor axis, and per-axis spin/component labels distinguish spin sectors. Every nonorthogonal basis record identifies its index variance and overlap metric/cross-overlap used for traces and contractions; contractions must never use a naive diagonal sum in a nonorthogonal AO basis. Legacy chemist-order scalar tensors are converted explicitly: AIM's `P2[p,q,r,s] = <E_pq E_rs - delta(q,r) E_ps> = <a†_p a†_r a_s a_q>` maps to canonical axes `[p,r,q,s]`. Preserve original order metadata when a lossless legacy round-trip is required. This supports same-species tensors, mixed-species tensors such as electron–nucleus 2-RDMs, and higher-rank joint tensors such as electron–proton–proton 3-RDMs without treating products of marginal densities as a joint density.

The state catalog is independent of which state supplies the primary WFX orbital payload. Preserve every solver state that was requested or solved, including roots with zero ensemble weight and roots whose RDM was not emitted; never collapse a state average into an unlabeled density or drop zero-weight roots. For every state, record solved/converged status, whether it belongs to the ensemble, the raw ensemble weight (including exact zero), whether it is the selected output state, and an explicit unresolved reason for unavailable identity or data. AIM-H5 `/rdm/state_catalog` is the canonical complete catalog. A file-local, zero-based `state_id` uniquely identifies a physical state across species and RDM ranks. It maps to producer, method, native root and source index base, symmetry/irrep, spin sector (including multiplicity and spin projection when available), label, energy, ensemble ID/weight, and status.

The WFX `<AIM RDM State Catalog>` contains one `<AIM State Identity Record>` per catalog state, including solved roots with zero ensemble weight. `<AIM State ID>` is a unique file-local zero-based int64 identifier. `<AIM State Solved>`, `<AIM State Converged>`, `<AIM State Selected>`, and `<AIM Ensemble Member>` are explicit 0/1 values; only an explicit selection sets `Selected`. Optional numeric values use explicit paired presence and value tags: `<AIM Has Native Root>` with `<AIM Native Root>` and `<AIM Native Root Index Base>` (plus `<AIM Native Root Resolved>` when present), `<AIM Has State Multiplicity>` with `<AIM State Multiplicity>`, `<AIM Has State Spin Projection>` with `<AIM State Spin Projection>`, `<AIM Has State Energy>` with `<AIM State Energy Hartree>`, `<AIM Has Ensemble ID>` with `<AIM Ensemble ID>`, and `<AIM Has Ensemble Weight>` with `<AIM Ensemble Weight>`. Optional text fields are `<AIM Producer>`, `<AIM Method>`, `<AIM State Symmetry>`, `<AIM State Spin Sector>`, `<AIM State Label>`, `<AIM Ensemble Label>`, and `<AIM State Data Status>`. A false `Has` flag forbids the corresponding value tag. Native root and its source index base must occur together; state ID `-1` is reserved only for a shared basis map and is invalid as a physical state identifier.

Each optional text value that AIM exposes through `aim_wfx_state_identity` must fit `AIM_WFX_STATE_TEXT_CAP`, which is 128 bytes including the C terminator. This also applies when AIM loads a state from AIM-H5 into the C identity record. Count bytes in the encoded value. Put detailed explanations in the applicable RDM coverage record or the native qualification receipt.

Repeated nested `<AIM RDM Block Link>` entries contain `<AIM RDM Record ID>`, `<AIM RDM Rank>`, `<AIM Density Kind>`, `<AIM WFX State Ordinal>`, and `<AIM RDM Storage>`. `RDM_BLOCK` links must resolve to the exact generic tensor record ID and agree in rank and density kind. `PRIMARY_ORBITALS` links point to the single selected standard WFX payload with record ID `-1`; `METADATA_ONLY` links use `-1` only when no tensor payload is present. A WFX ordinal is positive, one-based, and local to the rank/storage block; it is never interpreted as a solver root. A standard WFX payload may contain one selected orbital state while the AIM extension retains identities and tensors for every catalog state. If the producer cannot establish a mapping, preserve the file-local state ID and report the native root as unresolved rather than guessing.

For a catalog-selected spinor state, AIM resolves the rank-one spinor block and the matching active rank-two block independently. The spinor blocks and their generic tensors must agree in value and basis order. The legacy pair block uses chemist order, while the archive uses canonical order. AIM checks the active-to-parent map where the two blocks use different bases. An inconsistent binding fails the state selection. A selected correlated one-particle density without a bound pair keeps its pair observables unavailable.

An explicit native energy comparison checks the identity of the state AIM analyzed. If that state has a catalog identity, it must be selected, solved, and converged. Any energy recorded for it must agree with the supplied native value within the molecular tolerance. This applies to scalar and spinor densities.

A converged spinor state with fixed electron number one may have fractional occupations, as in a Kramers ensemble. Its electronic pair density is identically zero. AIM accepts this inference when the exact state explicitly reports rank-two electron–electron coverage as `NOT_APPLICABLE` and its bound one-particle matrix is positive semidefinite with trace one. This gives exact Hartree–exchange-correlation cancellation for the Coulomb, Gaunt and Breit pair operators. The basin localization index is $N_A^2$ and the distinct-basin delocalization index is $2 N_A N_B$. These use the integrated populations directly.

Every RDM record identifies rank, ordered species tuple, bra/ket basis IDs and dimensions, index/operator convention, spin/component convention, real/complex storage, normalization, density kind, basis scope, and bra/ket state IDs. Transition and response records retain both endpoint IDs and all perturbation metadata. WFX generic tensor records use `<AIM RDM Tensor Blocks>` with one `<AIM RDM Tensor Block>` per record. Each block carries the exact record ID, state endpoints, rank, repeated ordered axis species/basis/spin/dimension fields, convention and normalization metadata, explicit trace-presence/verification flags, optional complex trace values, and flattened row-major real and imaginary value arrays. Flattened array extents must equal the checked product of all axis dimensions, and values use the canonical axis order defined above.

AIM-H5 schema version 1 stores the same archive as structured groups, never depending on `/wfx_passthrough/raw_wfx_text`: `/rdm/state_catalog/state_<ordinal>`, `/rdm/tensors/record_<ordinal>`, `/rdm/basis_roots/root_<ordinal>`, `/rdm/basis_maps/map_<ordinal>`, and `/rdm/coverage/coverage_<ordinal>`. Each subgroup ordinal is dense, zero-based, fixed-width 20 digits, and records the original opaque state, tensor, basis, or coverage identifiers in datasets. Each collection has an explicit `record_count`. State fields retain explicit `has_*` flags and store optional values only when present; state links are nested exact references with their own count. Tensor axes retain separate ordered species, basis ID, spin component, and dimension fields; flattened real and optional imaginary arrays retain exact values and extents. Basis roots and maps are separate: roots carry an opaque ID and function count, while maps carry the parent/child IDs, state owner, dimensions, coefficients, and optional active map. `/rdm/basis_maps/wfx_orbital_basis_id` may name only a map ID. H5-to-WFX conversion rechecks that map against the current Extended MO coefficient ordering before emitting the binding; if it no longer matches, the map and tensor remain present but are not eligible to supply an exact WFX density.

`<AIM RDM Basis Maps>` contains explicit `<AIM RDM Basis Root>` entries with opaque basis IDs and function counts, followed by `<AIM RDM Basis Map>` records. Each map has an opaque child ID, parent ID, owner state ID (`-1` only for exactly shared maps), parent/child function counts, row-major real coefficients `[n_parent_functions,n_functions]`, optional imaginary coefficients of the same extent, and an optional zero-based active-to-parent map. Each parent must resolve to a registered canonical root or an earlier map of matching dimension; the map graph is acyclic. Map values are finite and IDs unique. Optional `<AIM RDM WFX Orbital Basis ID>` binds a map ID explicitly to the file's `<Extended MO Primitive Coefficients>` column ordering; exact use of a WFX 1-RDM requires both tensor axes to resolve to this ID with matching MO extent, and the coefficient map must match the actual Extended MO values. If this binding is absent or no longer matches the standard WFX orbitals, the tensor remains preserved but cannot supply that WFX density. AIM-H5 stores roots under `/rdm/basis_roots/` and maps under `/rdm/basis_maps/` without duplicating canonical basis primitives.

`<AIM RDM Coverage>` contains per-state coverage records keyed by state ID, rank, ordered species legs, and density kind. Status is one of `AVAILABLE`, `ACTIVE_SPACE_ONLY`, `APPROXIMATE`, `UNAVAILABLE`, `NOT_EXPORTED`, or `NOT_APPLICABLE`; an optional reason explains gaps. The first three statuses require a matching tensor record; the latter three prohibit one. Absence of a tensor or link alone never means unavailable. AIM-H5 stores coverage under `/rdm/coverage/`. Species-native shells use the `<AIM Species Basis Shell ...>` extension inside the corresponding quantum-species record.

For a fixed-number pure state, the ordered particle-counting trace is $\prod_s (N_s)_{\underline{k_s}}$, where $k_s$ counts legs of species/spin sector $s$ and $(N)_k$ is the falling factorial. Tracing out one leg of sector $s$ from a rank-$k$ tensor contracts that leg with its metric and gives $(N_s-k_s+1)$ times the matching rank-$(k-1)$ tensor. For number-sector ensembles, compare with the ensemble-weighted factorial moment, not the factorial of the mean population. A unit-normalized tensor declares its scale explicitly and has its corresponding expected trace. Transition tensors use the state-overlap contraction, not the diagonal-state particle-counting formula. Record actual and expected traces and contraction residuals; never rescale data to force closure.

For BIE, preserve and consume complete same-species and mixed-species pair densities for the selected state, including operator-required spin information. Electron–electron, electron–nucleus, and other pair sectors stay distinct. An active-space RDM is complete for full-basis BIE only when a closed inactive determinant, exact active/inactive orbital map, matching full 1-RDM, no active–inactive correlation assumption, spin sector, and reconstruction are explicit and the full tensor's trace/contractions verify; otherwise mark `basis_scope="active_space"` and report full pair-density BIE as unavailable. A one-RDM represented only by natural occupations is complete only when its basis and coefficients reconstruct the same matrix. Determinant-derived or cumulant approximations retain an explicit approximation label and never overwrite exact RDMs. Higher-rank tensors are retained when available and are not inferred from lower-rank products. BIE over species basin products $\Omega_A^{(s)}\times\Omega_B^{(t)}$ is distinct from integration over a joint zero-flux region in configuration space; label which partition was used. The 3D marginal field $\Gamma_{MC}$ does not define joint-manifold topology. Hamiltonian terms involving three particles require the corresponding rank-3 RDM, and full joint configuration-space topology requires the full-order joint density.

### 4.10 Observable coverage and choice of coordinates

Declare the operator, state or transition endpoints, selector, partition, coordinates and measure for every reported AIM quantity. Retain all available RDMs and consume the ranks and species sectors required by that operator. Verify adjacent-rank contractions where both tensors are supplied. A lower-rank marginal can determine a lower-rank observable even when the full joint state is unavailable.

| Quantity | Required data and coordinates |
| --- | --- |
| Instantaneous critical points and zero-flux basins | The selected 3D scalar field and spatial derivatives in a named frame. Standard electronic density topology uses the diagonal of the electronic 1-RDM. For relativistic states use the specified spatial slice of the four-current. For a multicomponent marginal selector use the relevant species 1-RDMs and the declared mass weights. |
| Stationary relativistic critical locus | A verified stationary state and its spatial field. The stationary extension has a time tangent and a zero time curvature. A nondegenerate spatial critical point gives a rank-three spacetime ridge. |
| Driven spacetime events and moving basin balance | The time-resolved state or coherent state data, the full $(t,x,y,z)$ gradient and Hessian, and time/mixed derivative provenance. For moving balance retain the current, the boundary velocity, and the continuity residual. Report the measured rank and signature at each event. Qualify worldtube closure separately from the event search. |
| Pair contributions to BIE | The selected state's 1-RDMs and all 2-RDM sectors needed by the stated Hamiltonian, including spinor components for the corresponding relativistic pair operator. Identify each species pair and the two basin coordinates. Count mixed species pairs once, with their signed charge product. |
| Joint topology and higher-order operators | Use the joint density of all particles in the reported configuration space, or the required rank for a specified marginal or operator. Identify internal-coordinate reductions, the metric or measure, and the joint zero-flux condition. A fourth configuration coordinate such as nuclear separation is distinct from coordinate time. |

When a request requires an unavailable state, RDM sector, field, or operator, report which input or implementation is missing. An automatic partial analysis must state its actual coverage. In particular, a passing one-body closure, a successful archive round trip, and a physical pair-density or joint-manifold calculation each require their own evidence.

For a native QC comparison, use the operator and state that produced the reference. Compute the molecular quantity independently of the regional integration. Preserve the raw direction of each residual in the evidence: AIM molecular minus native, AIM regional sum minus AIM molecular, and AIM regional sum minus native. Test all three against the declared tolerances. Record the regional quadrature estimate or convergence evidence and every convention needed to reproduce the molecular reference. The host acceptance contract is in [HOST_SYNC_SPEC.md](HOST_SYNC_SPEC.md#acceptance-for-an-electronic-state-exported-to-aim).

The default gradient partition uses scalar or Pauli $\rho$, or the spatial $J^0$ of a four-component state on a named slice. Opt-in current, stress-force, and other diagnostics are evaluated on that partition. Report Cartesian vector components with the operator, units, state, and frame. For a surface with the declared outward normal, a moving-boundary probability flux uses $\mathbf j\cdot\mathbf n-\rho v_n$ per unit area, with $v_n$ the surface's normal velocity in the same frame. State the extent and orientation of individual IAS patches and report the closed-boundary balance only with complete boundary data. A zero normal density gradient establishes the basin boundary condition. The current and stress must separately satisfy continuity and traction identities for their corresponding operators.

---

## 5. Periodic Crystal Topology & Symmetry-Guaranteed Zero-Flux Surfaces

1. **Torus Morse–Poincaré–Hopf Invariant:** On a smooth periodic density $\rho(𝐫 + 𝐑_{\mathbf{n}}) = \rho(𝐫)$ over the $d$-torus $\mathbb{T}^3 = \mathbb{R}^3 / \Lambda$, the alternating sum of non-degenerate critical points per primitive unit cell satisfies

$$
\chi(\mathbb{T}^3) = n - b + r - c = 0
$$

   (with Morse inequalities $n \ge 1$, $b \ge 3$, $r \ge 3$, $c \ge 1$). For example, a monoatomic body-centered cubic (`BCC`, $Im\bar{3}m$) crystal without non-nuclear attractors exhibits $n = 1$ `(3,-3)` nuclear attractor, $b = 7$ `(3,-1)` bond saddles ($4$ nearest-neighbor $\langle 111\rangle/2$ + $3$ next-nearest-neighbor $\langle 100\rangle/2$), $r = 12$ `(3,+1)` ring saddles, and $c = 6$ `(3,+3)` tetrahedral cage minima per primitive cell: $1 - 7 + 12 - 6 = 0$.
2. **Crystallographic Mirror / Glide / Inversion Zero-Flux Theorem:** If a surface patch $\Sigma \subset \partial Ω_A$ is invariant under a crystallographic mirror reflection $\sigma_n$ with normal $𝐧$ ($\sigma_n 𝐫 = 𝐫$ on $\Sigma$, $\sigma_n 𝐧 = -𝐧$), then periodicity and space-group invariance $\rho(\sigma_n 𝐫) = \rho(𝐫)$ imply $\sigma_n \nabla\rho(𝐫) = \nabla\rho(𝐫)$ on $\Sigma$, hence

$$
\nabla\rho(𝐫)\cdot 𝐧 = (\sigma_n \nabla\rho(𝐫))\cdot(\sigma_n 𝐧) = -\nabla\rho(𝐫)\cdot 𝐧 \implies \nabla\rho(𝐫)\cdot 𝐧 = 0
$$

   identically at every point of $\Sigma$ prior to any numerical ODE surface tracing.
   - **Monoatomic Bravais Crystal (`BCC Li`, $Im\bar{3}m$, #229):** The $6$ square $\{100\}$ Wigner–Seitz faces (Wyckoff `6b`, $D_{4h}$) and diagonal $\{110\}$ $\sigma_d$ planes lie on perpendicular mirror planes satisfying pointwise $\nabla\rho\cdot 𝐧 = 0$ (`~10^{-18}`), whereas at the $8$ hexagonal $\{111\}$ bond midpoints (Wyckoff `8c`, site symmetry $\bar{3}m = D_{3d}$ lacking $\sigma_h$), the three in-plane $C_2'$ dyads and the inversion-antisymmetric net face integral vanish to $10^{-18}$ while off-dyad points capture genuine $\sim 4.7\times 10^{-5}\;\mathrm{a.u.}$ $D_{3d}$ trigonal zero-flux surface puckering (`L(Ω_Li) = 0`, `N(Ω_Li) = Z = 3`).
   - **Heteroatomic Crystal (`Rock-Salt LiH`, $Fm\bar{3}m$):** Symmetry planes through Wyckoff `4a` (`Li`) and `4b` (`H`) constrain the zero-flux surface to meet symmetry axes orthogonally and enforce tetrahedral/octahedral angular symmetry, while the radial interatomic distance $r_{\mathrm{IAS}}(\theta,\phi)$ between `Li⁺` and `H⁻` deforms inward toward the smaller `Li⁺` core according to ionic charge transfer $q(\mathrm{Li}) \approx +0.99$, checked in the `Fm-3m` wedge mode and in explicit `C1` mode, which agree to within the quadrature error.
   - **Three-Mode Periodic Crystalline Zero-Flux Strategy (`crystal.ias_mode` / `--crystal-ias`):** `voronoi_polish` (default) locks active Wigner–Seitz faces that satisfy space-group mirror reflection and zero-flux invariance within `crystal.sym_tol`, while relaxing curved non-mirror or heteroatomic faces via steepest ascent accelerated by certified Lyapunov capture balls; `voronoi_only` performs fast Bragg-Slater power-Voronoi (or Wigner–Seitz) cell decomposition (`research_grade = 0` unless all active faces are mirror-locked); `owner_grid` runs composite-midpoint periodic steepest-ascent integration across the primitive cell.
3. **Automatic Symmetry-Preserving Γ-Centered k-Point Selector and Geometry Auto Mode (`AIM_KGRID_AUTO = 0`):**
   - Periodic k-point selection and molecular Auto mode are separate paths. `aim_select_kgrid_auto` infers periodic dimensionality from a lattice and atomic coordinates; periodic crystal constructors accept `nk_mp = AIM_KGRID_AUTO` to request their automatic mesh.
     1. **Periodicity Detection (`d ∈ {0, 1, 2, 3}`):** Zero-length lattice vectors are non-periodic. For a cell with atomic coordinates, a vector longer than 18 bohr is also treated as non-periodic when its length minus the atom-coordinate span along that vector exceeds 12 bohr. The remaining active directions define the k-grid dimensionality.
     2. **Point-Group-Preserving Γ-Centered Mesh:** Periodic axes use `N_j = max(1, ceil(R_k |b_j|/(2π)))` with `R_k = 30 bohr` for the insulating mesh; non-orthogonal cells round even counts up to odd Γ-centered values. This selects a mesh; it does not establish that the supplied density has a symmetry.
     3. **BCC Li Metallic Refinement:** The BCC Li built-in model probes the 30-bohr mesh and refines to `R_k = 50 bohr` when its band gap is at or below 0.02 Ha, with Fermi–Dirac smearing at `k_B T = 0.01 Ha`. The rock-salt LiH built-in model uses the 30-bohr mesh.
     4. **Molecular Auto Mode (`d = 0`):** `aim_wfn_from_geometry` accepts nuclear charges, coordinates, net charge, and multiplicity, uses a built-in compact spherical-harmonic Gaussian basis recipe, and runs native McMurchie–Davidson RHF/ROHF. With neutral charge and zero multiplicity, it uses the parity-based default (singlet for an even electron count, doublet for an odd count); it does not compare other spin states or basis sets. It returns `NULL` if no SCF attempt converges, and it does not guarantee the global electronic minimum.
     5. **Built-In Crystal Model from Geometry:** `aim_crystal_model_from_geometry` chooses the BCC Li model when `n_atoms = 1` and the rock-salt LiH model otherwise. It derives the model's cubic lattice constant from the supplied cell volume (`a = cbrt(2V)` for BCC Li, `a = cbrt(4V)` for rock-salt LiH) and requests that model constructor's automatic k mesh. Atomic identities and positions are ignored, as is cell shape beyond its volume. These are built-in test-model densities, not calculations on arbitrary crystals or predictions for lithium or lithium hydride. Zero-volume cells and model constants too small for complete lattice sums are refused without a default replacement; large rock-salt LiH cells also have known basin-population and torus-topology errors.
4. **Universal Certified Symmetry Projection Policy (`src/aim_sym.c`, `AIM_SYM_MAXIMAL` Default):**
   - `AIM` eliminates duplicate symmetry-equivalent computation everywhere via one centralized projection engine (`src/aim_sym.c`) supporting arbitrary 3D finite point groups $O(3)$ in arbitrary Cartesian orientation, continuous axial groups ($C_{\infty v}, D_{\infty h}$), and 3D space-group cosets $(R \mid \mathbf{t})$.
   - **Geometry + Full Quantum-State Certification:** A candidate operation $g = (R, \mathbf{t})$ is accepted only after verifying BOTH nuclear-frame covariance (atomic coordinates, charges $Z_A$ to `1e-9`, optional isotope masses, and external $\mathbf{E}, \mathbf{B}$ fields within `sym.geom_tol` default `1e-7`) AND full state invariance across multi-scale nuclear/valence/midpoint probe stencils (with the site-local sentinel) within the state tolerance of the run (ten times the SCF density convergence that the state declares, `1e-8` when it declares none, `--sym-state-tol` overriding both; Principle 1) covering $\rho$, $\nabla\rho$, $\nabla^2\rho$, $G$, $K$, spin density $\rho_s$, paramagnetic/spinor probability current $\mathbf{j}$, 1-RDM pair densities $\rho_1(\mathbf{r}_1,\mathbf{r}_2)$, and correlated XC-hole / 2-RDM modes. Asymmetric core holes, localized electrons on one center, broken-symmetry SCF states, and external fields automatically prune invalid operations without false symmetry; each rejected operation is reported with its residual.
   - **Four Projection Levels & Default:** (Level 1) unique nuclear/basin/CP/AutoAux orbit representatives (`n_orbits`) with covariant vector/axial-vector/rank-2 tensor unfolding; (Level 2) unique pairwise orbit representatives (`aim_sym_pair_orbits`), used where pair terms are formed (bond paths are traced by BCP orbits; the 6D $V_{\mathrm{xc}}(A,B)$ and the four-component $\delta(A,B)$ pair sums are not yet reduced by them); (Level 3) site-stabilizer fundamental angular wedges: in the basin flow the rectangle of the chart that is a fundamental domain of the rotations, mirror planes at any angle, inversion and rotoreflections of the attractor's stabilizer, built from the group operations (`aim_flow_sector_build`, from 0.0.2) and proved on streams at run time; the Becke fallback of the flow integrates the cell of each representative site on the wedge of that site's stabilizer in the group of its partition, with a product rule (Gauss-Legendre in $z$, midpoints in $\phi$) that is exact for the degree of the Lebedev rule it replaces when its nodes are carried onto the sphere of every site of the orbit, and a second rule of other nodes for the estimate of its error (`aim_flow_sector_rule`) (`aim_sym_site_wedge` and `aim_sym_reduce_sphere_rule` exist and are not yet used by the AOM grid); and (Level 4) the 0-iteration exact mirror disk in `aim_ias_gauss_maxwell_zero_ode`, taken whenever the shared state certifies a mirror that exchanges the two atoms (wavefunction or density source), and fundamental-domain seeding in critical-point searches. `AIM_SYM_MAXIMAL` is the default across the molecular `aim run` paths; `--symmetry report|off` (`--c1`) selects the independent `C1` calculation for parity cross-checks.

---

## 6. `G_{4+M_F,4+M_F,0|M_B,M_B}` Schwinger–Bader Architecture, Isomorphic Gibbs/Dyadics, & Sector Plugins

**Notation rule, geometric algebra versus kinetic energy:** published text and mathematics write the geometric algebra as 𝒢 (U+1D4A2, MATHEMATICAL SCRIPT CAPITAL G, typed as the character itself and never through `mathvariant`), for example 𝒢, 𝒢_{4,4,0}, 𝒢_{3,3,0}^+ and {dyadic, 𝒢}. Plain G is reserved for the Lagrangian-form kinetic energy density G(𝐫) and its integral G(Ω), and keeps its other ordinary uses (Green's functions, Gibbs, Gauss, constants and units). File names, C identifiers, URLs, slugs and code spans or blocks, including the algebra signatures quoted as code in this file, stay ASCII `G`.

1. **Neutral Orthosymplectic Super-Clifford Architecture (`G_{4+M_F,4+M_F,0|M_B,M_B}`):**
   - `AIM` unifies `ℒ_chem` across native solvers and external quantum-chemistry codes inside the non-degenerate split super-Clifford algebra $𝒢_{4+M_F,\,4+M_F,\,0 \mid M_B,\,M_B} \cong 𝒢_{4,4,0} \widehat{\otimes} 𝒢_{M_F,M_F,0} \widehat{\otimes} W_{M_B,M_B}$, with fixed 256-blade West-Coast base signature $(g_0,\dots,g_7) \sim (+1,-1,-1,-1,\,+1,-1,\,+1,+1)$:
     - `G_{1,3,0}` (`g_0..g_3`): four-component Dirac spinors $\psi \in 𝒢_{1,3,0}^+$ (`0` `_Complex`), Faraday bivector $F = \mathbf{E} + c I_4 \mathbf{B}$ ($I_4 = g_{0123}$), and Maxwell stress sandwich $-\frac{1}{8\pi} F v F$;
     - `G_{1,1,0}` (`g_4, g_5`): null Witt pair $e_o = \frac{1}{2}(g_4+g_5)$, $e_\infty = g_5 - g_4$ ($e_o\cdot e_\infty = -1$), Bader virial dilation bivector $D_{\mathrm{vir}} = e_o \wedge e_\infty = g_4 g_5$ ($D_{\mathrm{vir}}^2 = +1$), and origin-covariant charged-basin dipoles $D_A = \mathbf{d}_{\mathrm{raw}}(\Omega_A) + Q(\Omega_A) e_o$ under spatial translation rotor $T_{-\mathbf{Y}_0} = 1 + \frac{1}{2}\mathbf{Y}_0 \wedge e_\infty$;
     - `G_{3,3,0}^+ \subset G_{4,4,0}^+` (`(g_1,g_2,g_3)` paired with `(g_4,g_6,g_7)`): lossless bijective isomorphism $B_M = \frac{1}{2}\sum_{i,j=1}^3 M_{ij}(w_i \wedge w^j)$ (`[B_A, B_B] == B_{[A,B]}`) keeping classic $3\times 3$ **Gibbs vectors and dyadics** (`Hessian`, Bader quantum stress $\sigma_{ij}$, Maxwell stress $T^{\mathrm{EM}}_{ij}$, atomic quadrupoles) side-by-side with `G_{4,4,0}` (`< 10^{-15}` CTest parity).
2. **Relativistic electron-sector density and horizon status:**
   - Hestenes's polar decomposition gives the electron-sector time component $\Gamma_e = J_e^0 = \psi_e^\dagger\psi_e = |\psi_L|^2 + |\psi_S|^2 \ge 0$. It can vanish at nodes. It is not the nonrelativistic all-particle MC-AIM field $\Gamma_{\mathrm{MC}}$ defined in §6.6 and does not by itself establish a basin surface.
   - The current `aim_dirac_polar_mth` routine returns this electron-sector density and polar bilinears. The horizon selector records metadata; the Compton/Erf kernels are exposed separately and are not consumed by the core basin or BIE integration path. A positive Compton effect and its role in a basin definition remain future, unvalidated work.
3. **Polynomial-Scaling 3-Tier Sector Plugin Contract (`aim_sector_plugin`):**
   - Rather than materializing $2^{2 M_F}$ Fock blades, solvers register in-process (`aim_wfn_from_sector_plugin`) or load dynamically at runtime (`aim_plugin_load_dso` via `dlopen` / `LoadLibraryA` exporting `aim_plugin_init_v1`), streaming compressed $\mathfrak{osp}(2M_F\mid 2M_B) \to 𝒢_{4,4,0}$ moments under three explicitly tagged XC tiers: `AIM_XC_EXACT_2RDM` (exact inactive + active 2-RDM cumulant), `AIM_XC_LOWRANK_MODES` (Cholesky/DF/geminal modes with raw truncation residual reported), and `AIM_XC_KS_DFT` (tagged Kohn–Sham DFT adapter, never conflated with exact 2-RDM `BIE`).
4. **Priority First-Class Registry of Five `G`-Exclusive Subsystem Observables (Inaccessible to Classical $3\times 3$ Dyadics):**
   - Because $\mathbb{R}^3 \otimes \mathbb{R}^3 \cong \mathbf{1}^+ \oplus \mathbf{3}^+ \oplus \mathbf{5}^+$ under $O(3)$ is strictly parity-even, single-valued under $\mathrm{SO}(3)$, origin-fixed, and purely spatial, `AIM` prioritizes five native $𝒢_{4+M_F,4+M_F,0\mid M_B,M_B}$ subsystem observables to which classical $3\times 3$ dyadics are structurally blind:
     1. **Signed Electromagnetic Pontryagin Chirality (`Grade 4` of $F^2/(8\pi)$):** $\Pi_{\mathrm{EM}}(\Omega_A) = \frac{1}{4\pi}\int_{\Omega_A} (\mathbf{E}\cdot c\mathbf{B}_{\mathrm{au}})\,d^3r$, separating $(R)$ vs $(S)$ parity enantiomers (`3x3` Maxwell stress dyadic difference $= 0$).
     2. **Relativistic MTH Pseudoscalar & Klein Angle (`Grade 4` of $\psi\tilde{\psi}$):** $\Omega_{\mathrm{ps}}(\Omega_A) = \int_{\Omega_A} \omega\,d^3r$ and $\beta(\mathbf{r}) = \operatorname{atan2}(\omega, \sigma)$ (`aim_dirac_polar_mth`), separating opposite relativistic spinor helicities and atomic parity violation (`3x3` spatial Hessian difference $= 0$).
     3. **Double-Cover $\mathrm{Spin}^+(1,3)$ Holonomy Sign (`Even Spinor Rotor` $R$):** Loop holonomy $h(\mathcal{C}) = \operatorname{sgn}\langle R(2\pi)\widetilde{R}(0)\rangle_0 \in \{+1, -1\}$ around conical intersections, Kramers pairs, and half-quantum Aharonov–Bohm rings (`SO(3)` dyadic difference $= 0$).
     4. **Origin-Invariant Conformal Ion Multipole Bundle (`Grade 1` of $𝒢_{1,4,0} \subset 𝒢_{4,4,0}$, spatial vectors of square $-1$ as in the West-Coast signature, with $e_+^2 = +1$ and $e_-^2 = -1$; the Euclidean conformal algebra with spatial squares $+1$ is $𝒢_{4,1,0}$):** $D_A = \mathbf{d}_{\mathrm{raw}}(\Omega_A) + Q(\Omega_A) e_o$ (`aim_covariant_dipole44`), preserving $D_A^2 = -|\mathbf{d}_{\mathrm{raw}}(\Omega_A)|^2$ under arbitrary origin shifts on net-charged basins.
     5. **Fermion–Boson $\mathfrak{osp}(2M_F\mid 2M_B)$ Vibronic & Polaritonic Basin Cumulants:** Non-adiabatic nuclear recoil and cavity-photon Weyl moments (`fetch_weyl_moments` in `aim_sector_plugin`) distinguishing vibronically entangled states that share an identical electronic 1-RDM.
5. **Zero-ODE Variational Surface Solver (`v1.4.0`):**
   - Steepest-ascent trajectories $\dot{\mathbf{r}} = \nabla\rho(\mathbf{r})$ are characteristics of the linear first-order PDE $\nabla\rho\cdot\nabla\Theta_A = 0$. `AIM` provides one **zero-ODE** public solver, for an interatomic surface patch, alongside ray-bisection quadrature:
     1. **Bounded-Ball 2D Chebyshev–Fourier IAS Collocation + Gauss–Maxwell Boys Surface Flux (`aim_ias_gauss_maxwell_zero_ode` / `aimIASGaussMaxwellZeroODE`):** Solves the algebraic zero-flux residual $\frac{\nabla\rho\cdot\mathbf{n}_{\mathrm{out}}}{|\nabla\rho|\,|\mathbf{n}_{\mathrm{out}}|}\,\rho^{0.15} = 0$ on $\mathcal{S}_{A\mid B} \cap B_{R_{\mathrm{ball}}}(\mathbf{R}_A)$ via analytical-Hessian damped Gauss–Newton collocation (the `0`-iteration short-circuit to the circular mirror disk of a molecular $\mathrm{Pin}(4,4)$ reflection exchanging $A \leftrightarrow B$ is taken from 0.0.2 whenever the symmetry state of the run certifies that mirror; in 1.7.1 it was never taken), closes $\partial(\Omega_A \cap B_{R_{\mathrm{ball}}})$ with the analytical spherical cap on $S_{R_{\mathrm{ball}}}(\mathbf{R}_A)$ to cancel all $1/r^{\ell+2}$ multipole tails identically, and obtains $Q(\Omega_A) = \frac{1}{4\pi}\oint \mathbf{E}_{\mathrm{tot}}\cdot\mathbf{n}_{\mathrm{out}}\,d\mathcal{S}$ with **zero ODEs and zero 3D volume grid points**. A pair whose bond path does not join $A$ and $B$ (a density maximum between the nuclei, as the non-nuclear one midway in Li$_2$, or a third atom on the segment) has no single surface $\mathcal{S}_{A\mid B}$ and is refused with `AIM_ERR_UNSUPPORTED` (since 1.7.1): the bond path of the saddle found must end at both atoms, and two minima of the density at the 25 sample points of the segment refuse the pair before a saddle is chosen. Where the search for a bond saddle runs and finds none, as for the para carbons of benzene, the status is `AIM_ERR_CONVERGE` (-6) instead (1.7.0 answered those from the ring point).
     2. **No trajectory-free basin integrator is provided.** `aim_integrate_basins_zero_ode` / `aimIntegrateBasinsZeroODE` keep their historical names for compatibility, **are not zero-ODE**, and return the results of `aim_integrate_basins`. That integrator takes **every** segment of every ray from a nucleus whose points ascend to it (probes every 0.3 bohr to 8 bohr, then in ratios of 1.3, shortened near any nucleus more than 6 bohr from the origin of the rays, out to $10^4$ bohr with BIE; without BIE a ray ends, never running to infinity, once it is 4 bohr beyond every nucleus and the density is negligible; an ascent that ends on a maximum of density $10^{-8}$ or more (Gaussian tail maxima included) missing from the attractor list leaves the basin report unconverged, and its starting point goes to the listed attractor nearest to that point, so that such a basin is shared among the listed attractors by distance on every call path (since 1.7.1; 1.7.0 took the attractor nearest to the maximum, which rounding decides when it lies midway between two, as in Li$_2$)), follows $\nabla\ln\rho$ so that ownership stays defined where $\rho$ underflows, maps the unbounded segment so that the $r^{-4}$ field-energy tail is integrated, places each crossing with an ascent error of $3\times10^{-7}$ bohr per step, at both ends of its bracket since 1.7.1 (1.7.0 kept the owners of its coarser samples there; a looser ascent biased $L(\Omega)$ by $10^{-5}$ hartree on every grid) unless the ray's list of 2048 points fills first, which takes on the order of a hundred changes of owner along one ray (the basin report then counts the ray as unconverged), and integrates over directions $(\theta,\phi)$ about a pole towards a neighbouring atom. Between probes it finds the thin sheets of the basin that separate two other basins, by bisecting every change of owner, and the shallow gaps, by following minima along the ray of the smallest $|\nabla\ln\rho|$ met on the ascent (it vanishes on an interatomic surface). Where a ray grazes a surface the ray integral has a square-root onset along a curve of directions, so each meridian is split at the polar angles where the set of surfaces met changes, with a quadratic change of variable towards them, and refined with Gauss–Kronrod 7/15 panels; the meridians are integrated over $\phi$ adaptively with the same rule. The partition and both rules see the density only through callbacks (`aim_basin_field`) and a list of attractors, which `aim_integrate_attractor_basin` (`aimIntegrateAttractorBasin`) lets the caller supply, non-nuclear ones included. `aim_integrate_density_basins` (C17 and the Wolfram FFI) takes that list from the sampled critical-point search and so gives a non-nuclear maximum its own basin; it refuses a list in which a nucleus has no maximum or several within 0.3 bohr, reports a Poincaré–Hopf mismatch, carries no completeness guarantee and computes no BIE. The other entry points still assume one attractor per nucleus. The C17 and Wolfram FFI `aim_integrate_density_basins` default now uses Biegler–König natural-flow coordinates and may retry with a flagged legacy ray fallback; it has no BIE or completeness guarantee. The pointer-free native Wolfram reference retains the legacy ray and angular rules (`aimIntegrateAttractorBasin`) and intentionally does not mirror the C default, so algorithm-parity comparisons use the explicit C `_ray` entry point. It has no native mirror of the critical-point search and hence none of `aim_integrate_density_basins`. The atomic BIE energies therefore cover space exactly once. `aim_integrate_atom_adaptive` takes tolerances and a ray budget and reports achieved radial and angular error estimates; they are differences of embedded rules, not bounds, and a segment or gap that neither search shows can be missed. A listed attractor is checked to be a maximum, and each capture ball is also sampled along the principal axes of the maximum, so that a small basin between saddles close to its maximum is much less often swallowed and reported converged (the checks are sampled, not a proof; the model cases are in `tests/test_basin_exact.c`). Steepest-ascent ownership traces centralized adaptive Tsit5(4) steps and switches automatically to stiffly-accurate L-stable Rodas5P with the exact unit-gradient Jacobian beside nearly degenerate critical points (`src/aim_ode.c`). Where two nuclei or two listed attractors are closer than 1 bohr, the lengths built into the integrator are taken in units of that distance. `converged` also requires the summed radial estimates to meet the tolerances and the integral of $K - G$ to lie within 20 times the tolerance of its radial rule (since 1.11.0). Per-atom BIE energies converge much more slowly than populations (the far field is shared by solid angle). The surface solver of item 1 treats one pairwise surface inside a ball; it is not a general whole-basin solver.
6. **Multicomponent densities, reduced density matrices, and the proposed horizon notation:**
   - Use the [evolving natural atom and natural IAS](MULTICOMPONENT_HANDOFF.md#the-evolving-natural-atom-and-natural-interatomic-surface) as the subsystem geometry. Carry one shared time through the physical-space, pair, and triple views. Record caps, side motion, relative flux, and sources. Classify spacetime critical events with the full time–space Hessian, including its mixed blocks.
   - The nonrelativistic MC-AIM field is $\Gamma_{\mathrm{MC}}(\mathbf{r}) = \sum_s (m_e/m_s)\,\rho_s^{(1)}(\mathbf{r})$, where each $\rho_s^{(1)}$ is a species number-density marginal from the same many-particle state and common body-frame coordinate. It is nonnegative, not guaranteed strictly positive. Its 3D zero-flux basins are defined from $\nabla\Gamma_{\mathrm{MC}}\cdot\mathbf{n}=0$. The current `aim_wfn` topology and basin APIs remain electron-density APIs; the optional provider callback is not wired into those solvers.
   - Keep the relativistic electron-sector field $\Gamma_e=J_e^0=\psi_e^\dagger\psi_e\ge0$ separate from $\Gamma_{\mathrm{MC}}$. The current Dirac polar routine returns $\Gamma_e$, not the all-particle MC-AIM field.
   - Use species- and order-labeled reduced densities: $\gamma_s^{(1)}$, $\Gamma_{st}^{(2)}$, $\Gamma_{epp}^{(3)}$ for full non-Born–Oppenheimer H$_2^+$, and $\Gamma_{eHD}^{(3)}$ for full non-Born–Oppenheimer HD$^+$. The diagonal of each full three-body density is the joint coordinate probability; contractions give the lower-order marginals. In ordered particle-counting normalization, the H$_2^+$ $epp$ trace is $N_eN_p(N_p-1)=2$, while the unit-normalized joint probability integrates to 1; state the convention explicitly. The HD$^+$ $eHD$ trace is $N_eN_HN_D=1$. $\Gamma_{\mathrm{MC}}$ is built from one-body marginals, while pair and three-body densities describe correlations. Do not conflate 3D $\Gamma_{\mathrm{MC}}$ topology with topology of a joint configuration-space density.
   - A full non-Born–Oppenheimer three-particle state may be represented after center-of-mass and rotational reduction by the three interparticle distances, with the appropriate internal-coordinate measure and triangle domain. H$_2^+$ additionally has proton-exchange symmetry under interchange of the two electron–proton distances; HD$^+$ does not have H–D exchange symmetry. Any low-rank, natural-function, or other numerical “factor” decomposition of a 3-RDM must state its convention and must not be treated as a unique physical topology by itself. A fixed-R mass-only model has no quantum nuclear coordinates and therefore no proton RDM; report its electronic-density and basin changes separately from this later three-body rung.
   - For H$_2^+$, proton exchange statistics couples spatial exchange symmetry to nuclear spin and rotational state; for HD$^+$, H and D are distinguishable. A labeled equal-mass control has the same symmetric spatial ground state under the spin-free Coulomb Hamiltonian, so it is a useful null control, not a new density term. An exchange-odd sector is a distinct state and must be labeled with its spin/rotational assumptions.
   - The indexed $\Gamma_{i,j}(\mathbf{r})$ / $\Gamma_i^\mu(x)$ polymomentum matrix and positive Compton-horizon construction remain proposed notation/models, not implemented zero-flux contracts. Their definitions and claims require independent derivation before entering the ABI or site conclusions. Orbital/spinor RDM matrix elements are written $\rho_{pq}(\mathbf{r})$ and remain distinct from spatial species marginals.

7. **Mandatory Centralized `Tsit5(4)` + `Rodas5P` Adaptive ODE & Error-Controlled Quadrature Policy (`v0.0.2`):**
   - `aim_integrate_basins` / `aim_integrate_density_basins` / `aim_integrate_atom_adaptive` and all numerical observable, ETO, Stark, H$_2^+$/HD$^+$, crystal, and 4c BIE integrals route through centralized adaptive error-controlled quadratures in `src/aim_quad.c` (`quad.tol`, `quad.max_radial_panels`, `quad.max_lebedev`, adaptive 7/15 Gauss–Kronrod 1D/radial panels, and error-controlled spherical Lebedev ladders with certified point/space-group symmetry projection); legacy fixed `n_rad` / `n_theta` / `n_phi` / `--radial` / `--lebedev` arguments are eliminated from C ABI and CLI APIs, while `aim_integrate_basins_tol` sets explicit convergence tolerances directly.
   - All ODE and streamline integrations across `libaim` use solely the centralized adaptive 5(4) Tsitouras (`Tsit5(4)`) and stiffly-accurate L-stable Rosenbrock–Wanner (`Rodas5P`) engine in `src/aim_ode.c` (with `Pin(4,4)` mirror-plane stage guards and scale-proportional vacuum tail acceleration in star-domain ray-bisection). Other Runge–Kutta tableaus (`RK2`, `RK4`, `RK23`, Dormand–Prince) and fixed-step, Euler, or exponential-linearization ODE steppers are prohibited repository-wide and rejected statically by `aim_lint`. Fixed-order/fixed-step quadratures (`gauss_legendre`, `gauss_laguerre`, `trapezoid_rule`, `composite_midpoint`, `simpson_rule`) and raw `aim_lebedev_sphere` calls outside `src/aim_quad.c` are likewise prohibited and rejected by `aim_lint`.
   - `aim_h2p_lchem_max` (`aimH2pLChemMax` / `aimCH2pLChemMax`) evaluates a finite variational Laguerre–Legendre prolate-spheroidal ETO model for $\mathrm{H}_2^+$ and $\mathrm{HD}^+$. Its `E_QED_tot` is only the fixed-nucleus electronic leading $\mathcal{O}(\alpha^3)$ Bethe-log radiative contact term, using piecewise-linear interpolation of Korobov, Hilico, and Karr's published nonrelativistic Bethe logarithm table over $0 \le R \le 7$ bohr. QED-enabled calls outside that range are rejected. Nuclear-recoil $\mathcal{O}(\alpha^3)$ terms and higher radiative orders are omitted; this output is not a complete molecular QED correction. The other flags expose model terms and do not imply independent validation. With `rung_flags = 0`, the result recovers the clamped $\mathcal{L}_{\mathrm{BO}}$ baseline (`Principle 7`).

8. **Foundations: the three axioms and the First Principles page (the register entries K1 to K3 were approved by the maintainer on 2026-12-12, register version 1.6; the basin/atom wording of K3, E2, E7 and E9 was approved on 2026-12-18, register version 1.7; the page itself is in review):**
   - [`site/first-principles/source.txt`](site/first-principles/source.txt), built to the page `first-principles` of the site, is the project's statement of its foundations and the source that the register, this document, the other pages and the code cite for them. Where one of them disagrees with it, the disagreement is a defect to be resolved by a recorded revision. Revise it by the rules of its section 13: edit the source, never the HTML; claim identifiers `FP-nn` are permanent; a status rises only with evidence the builder can check (`tools/build_first_principles.py`, and `--check` in review); every change to an axiom is a row of its revision history.
   - **K1 (the law).** The stationary action of $\mathcal{L}_{\mathrm{chem}}$, gauge covariant, on flat spacetime of signature $(+,-,-,-)$; in space, on a named slice, its Pauli–Schrödinger reduction. **K2 (subsystems).** A subsystem is a region of a named slice, its observables are regional integrals of local densities of the slice, and the kinetic energy of every region is nonnegative. **K3 (basins and atoms).** A region is closed when the first variation of its regional action under every local real rescaling of the amplitude, $\delta\psi=\varepsilon\psi$, has no boundary term other than one that is identically zero. $\Omega$ is a **basin** when it is closed, open, and its closure contains exactly one attractor of the positive density $\rho_u=\psi^\dagger\psi$ of the slice; attractors need not be at nuclei. A basin is an **atom** when it contains exactly one nucleus, and a **non-nuclear basin** when it contains none. The phase channel is not asked to close: its boundary term is the allowed current.
   - **Basin vocabulary (not part of the axiom).** A *nucleus* is a centre with positive nuclear charge in the Hamiltonian; ghost centres and classical external point charges are not nuclei. A basin that contains more than one nucleus is a *multi-nuclear basin*: it is reported as such and never divided. A union of basins is a *superbasin*, not a basin. A nucleus lying exactly on a zero-flux surface belongs to no atom and is reported, not assigned. Populations and energies are defined on every basin; the charge $q = Z - N$ is defined for an atom, a non-nuclear basin reports $N$ and $q = -N$, and a multi-nuclear basin reports $N$ and the sum of its nuclear charges.
   - **Consequences that code may rely on, each with its status on the page:** the representative of the kinetic density is $G=\tfrac{\hbar^2}{2m}(D\psi)^\dagger\!\cdot D\psi$, not the Laplacian form $K$ (FP-06, Lean); the atomic boundary condition is $\nabla\rho\cdot\mathbf{n}=0$ and no multiple, constant or monotone function of $\rho$ changes it (FP-10, FP-12); a closed region with one attractor is the basin of that attractor up to a set of measure zero (FP-18); the critical points obey $n-b+r-c=1$ (FP-23).
   - **Notation fixed by the page.** $J^0$ always means $\psi^\dagger\psi$ (never $-\tfrac{\hbar^2}{4m}\nabla\rho$); that vector is the *dilation flux* $\mathbf{F}=-\tfrac{\hbar^2}{4m}\nabla\rho$. $\rho_u=u_\mu J^\mu/c$ is the density of a named slice $u$; $\rho_S=\bar\psi\psi$ (indefinite) and $\rho_{\mathrm{prop}}=\tfrac1c\sqrt{J\cdot J}$ are distinct fields and are not interchanged with $\rho_u$. $K-G=-\tfrac{\hbar^2}{4m}\Delta\rho$. A statement is tagged proved in Lean, checked exactly, argued, recalled or open, and no claim in code comments, documentation or the site may be stronger than its tag.
   - **Selector tiers.** A field proposed as the selector of the atoms is scored by the five marks in the First Principles page, section 9. Green fields meet all five, Yellow fields meet four, and Red fields meet three or fewer. A Yellow result reports each open or failed mark, and Red fields are available for diagnostics. A mark counts when it holds or is inapplicable. The registry records current and best-case tiers in `schemas/selectors.json` and exposes them through `aim_selector_count`, `aim_selector_get`, `aim_selector_find`, and `aim_selector_tier_of_marks`. M1 is variational origin, M2 is closure of regional kinetic and virial energies, M3 is nonnegativity, M4 is a partition fixed by the attractors, and M5 allows charge to cross a boundary. Scalar and Pauli $\rho$ and its increasing transforms are Green. Four-component $J^0$ on a named spatial slice is Yellow with M1 open. Spacetime $J^0$ is Yellow with M2 open for dynamical-field moving-boundary balance. An increasing transform has positive derivative and preserves the direction of the density gradient, so physical densities and population integrals use the underlying $\rho$ partition. A diagnostic needs its own operator, frame, units, and balance test. Promotion to a selector requires a physical definition and evidence for every mark.
   - **Where the project parts from Bader's setting.** In chapter 8 of Bader (1990) the potentials are given and the action has no field term. In $\mathcal{L}_{\mathrm{chem}}$ the field is dynamical and the on-shell density of a region is not zero ($(E^2-B^2)/8\pi$ from the Maxwell term); the limit $c\to\infty$, $\lambda_C=\hbar/mc\to0$ returns the given-field setting (section 4.4 of the page, FP-32 to FP-35). A code path must say which of the two it implements.

---

## 7. Machine-Readable Specification Block

All automated verifiers (`tests/test_conventions.c`, `wolfram/AIM.wl`, and `tools/build_site.py`) parse the JSON block between the sentinel markers below directly from this file.

<!-- AIM_CONVENTIONS_JSON_BEGIN -->
```json
{
  "schema": "aim.conventions.v1",
  "version": {
    "major": 0,
    "minor": 0,
    "patch": 2
  },
  "wfx_standard_version": "AIM-WFX-3.0",
  "aim_h5_standard_version": "1.0.0",
  "super_clifford_algebra": {
    "signature": "G_{4+M_F,4+M_F,0|M_B,M_B}",
    "base_algebra": "G_{4,4,0}",
    "base_dim": 256,
    "base_metric_west_coast": [1, -1, -1, -1, 1, -1, 1, 1],
    "keep_gibbs_dyadic_isomorphism": true,
    "plugin_abi_version": 1,
    "xc_tiers": ["NONE", "EXACT_2RDM", "LOWRANK_MODES", "KS_DFT", "HF_EXCHANGE", "UNAVAILABLE"],
    "horizon_modes": ["AUTO", "SHARP", "COMPTON"],
    "priority_beyond_dyadic_observables": [
      "pontryagin_em_chirality_grade4",
      "mth_pseudoscalar_klein_angle_grade4",
      "spin_double_cover_holonomy_rotor",
      "conformal_charged_ion_bundle_grade1",
      "osp_vibronic_polaritonic_weyl_cumulants"
    ]
  },
  "host_integrations": [
    "DIRAC",
    "Dalton",
    "OpenMolcas",
    "PySCF",
    "CP2K"
  ],
  "auto_kgrid": {
    "r_k_insulator_bohr": 30.0,
    "r_k_metal_bohr": 50.0,
    "metallic_gap_threshold_ha": 0.02,
    "vacuum_slab_gap_bohr": 12.0,
    "gamma_centered": true
  },
  "triple_stack": {
    "allowed_library_languages": [
      "ISO_C17"
    ],
    "c_standard": "c17",
    "forbid_vla": true,
    "forbid_c_complex": true,
    "forbid_c_threads_h": true,
    "forbid_mutable_globals": true,
    "hosted_relpath_h": "hosted/aim.h",
    "hosted_relpath_c": "hosted/aim.c",
    "parallel_backends": [
      "serial",
      "openmp",
      "osthreads",
      "custom_callback"
    ],
    "linalg_tiers": [
      "system_blas_lapack",
      "fetch_reference_lapack",
      "internal_c17_mathlib"
    ],
    "deterministic_reduction": true,
    "notebook_forbidden_in_source": true,
    "notebook_build_relpath": "notebooks/AIM_Reference.nb",
    "wolfram_seat_cap": 4
  },
  "principles": [
    "project_by_maximal_symmetry_with_c1_check",
    "analytic_derivatives_and_integrals_first",
    "pure_side_effect_free_functions",
    "bit_deterministic_parallel_reductions",
    "unforced_physical_honesty",
    "scale_relative_conditioning_and_cliff_regularizers",
    "exact_telescopic_lchem_to_lbo_recovery"
  ],
  "units": {
    "system": "Gaussian atomic units",
    "hbar": 1.0,
    "m_e": 1.0,
    "e_charge": 1.0,
    "four_pi_eps0": 1.0,
    "c_au": 137.035999084,
    "poisson_rhs_factor": 12.566370614359172,
    "maxwell_energy_divisor": 25.132741228718345
  },
  "signs": {
    "electric_field_from_potential": -1,
    "basin_normal_orientation": "outward",
    "gradient_kinetic_G_prefactor": 0.5,
    "laplacian_kinetic_K_prefactor": -0.5,
    "bader_lagrangian_laplacian_prefactor": -0.25,
    "bader_lagrangian_relation": "K - G",
    "kato_cusp_slope_per_Z": -2.0,
    "one_electron_cumulant_lambda": -1.0
  },
  "basis": {
    "default_harmonics": "spherical",
    "max_angular_momentum": 16,
    "keith_wfx_max_type_id": 84,
    "keith_reverse_lex_switch_l": 5,
    "spherical_shell_sizes": [1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33],
    "cartesian_shell_sizes": [1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 66, 78, 91, 105, 120, 136, 153],
    "p_shell_order": ["x", "y", "z"],
    "d_spherical_order": ["xy", "yz", "z2", "xz", "x2-y2"],
    "d_cartesian_keith_wfx_order": ["xx", "yy", "zz", "xy", "xz", "yz"],
    "d_cartesian_lex_order": ["xx", "xy", "xz", "yy", "yz", "zz"],
    "supported_wavefunction_formats": [
      "wfn_classic",
      "wide_wfn_freeform",
      "wfx_keith_1_0",
      "pga_wfx_2_0",
      "aim_wfx_3_0",
      "aim_h5_v1_0"
    ]
  },
  "topology": {
    "attractor_signature": [3, -3],
    "bond_signature": [3, -1],
    "ring_signature": [3, 1],
    "cage_signature": [3, 3],
    "isolated_euler_characteristic": 1,
    "periodic_3d_euler_characteristic": 0,
    "spacetime_metric_signature": [1, -1, -1, -1]
  },
  "honesty_and_site": {
    "forbid_forced_closure": true,
    "density_symbol": "\u2112",
    "integral_symbol": "L",
    "bo_subscript": "BO",
    "bie_canonical_name": "BIE",
    "site_forbidden_substrings": [
      "Eric",
      "DMN",
      "Proper IQA"
    ],
    "new_page_forbidden_substrings": [
      "Oviedo",
      "Pend\u00e1s",
      "Pendas",
      "Blanco",
      "Proper IQA",
      "AIM IQA"
    ],
    "new_page_forbidden_substrings_exceptions": [
      "legacy-literature appendix and include/aim/legacy.h: the IQA citation Blanco, Martin Pendas, Francisco, J. Chem. Theory Comput. 1, 1096 (2005) only"
    ]
  }
}
```
<!-- AIM_CONVENTIONS_JSON_END -->

---

## 8. Molecular ion reference observables

For clamped H₂⁺ at exactly 2 bohr, the parallel and transverse electronic
dipole polarizabilities are 5.07765 and 1.75765 in atomic units. The axial
Stark coefficient is `c2 = −α_parallel/2` when the field energy is expanded
as `E(F) = E(0) − μF + c2 F² + …`. Use fields of both signs when a linear
term is present. [Static dipole polarizability, Table 6](https://arxiv.org/pdf/0812.4595)

At the same geometry the nonrelativistic clamped H₂⁺ isotropic electronic
shielding is 11.4296 ppm. Choosing the observed nucleus as the gauge origin
gives a diamagnetic contribution of 15.1295 ppm. A radial average of the
electronic shielding and a fully coupled electron–nuclear current response
have different operators. [Babb, Table I](https://arxiv.org/pdf/atom-ph/9509003)

The clamped ETO solver converts the isotropic Biot–Savart current response,
each regional contribution, and its reported origin shift to ppm using
`10⁶/c²` with the requested finite model speed of light. The Schrödinger
limit (`c_au >= 10⁷`) uses the physical inverse fine-structure constant
137.035999084 in this conversion. The isotropic susceptibility stays in
atomic units as an energy derivative with respect to the uniform field.
For a fixed point proton the corresponding Dirac 1s shielding is
17.752998593639 ppm, compared with 17.750451506811 ppm in the Schrödinger
limit. [Stefańska and Szmytkowski, Eq. 3.39](https://arxiv.org/abs/1102.3853)

The independent Pauli benchmark uses the intrinsic, spin-averaged magnetic
response of the free point-particle ion in its center-of-mass rest frame.
For each nucleus the coefficient of its Zeeman term is
`−g_A q_A I_A·B (1−σ_A)/(2m_A)`. The report converts the dimensionless
shielding to ppm. The order-α² operator includes the direct spin terms and
the mixed orbital-current and spin–orbit response of all three particles.
It uses its own variational spatial `J=0` ground state and transverse
`J=1` response space. The electronic control reports
`10⁶ (1−|g_bound|/2)` at the same order with free-electron g=2. For H₂⁺
the reference value is 20.3552762 ppm.
[Pachucki, Eqs. 10–19](https://doi.org/10.1103/PhysRevA.108.062806)
[Kullie et al., Table IV](https://arxiv.org/html/2508.04242v1#S3.T4)

Finite nuclear mass changes the Hamiltonian. For the nonrelativistic free
three-body ground state, H₂⁺ and HD⁺ have total energies of −0.597139063079
and −0.597897968609 Ha, respectively, with separated bare nuclei and a free
electron as the zero. The calculated same-angular-momentum `J=0` spacing
between the ground and first vibrational states is 2191.099519 and
1912.971405 cm⁻¹, respectively. The ground-state mean nuclear separations
2.063913867 and 2.054803238 bohr are three-body expectation values.
[Hijikata et al., Tables III and V](https://www.qcri.or.jp/lab/wp-content/uploads/2011/07/p360.pdf)

The measured same-rotation fundamentals are 2191.126614(17) cm⁻¹ for H₂⁺
and 1912.99455(154) cm⁻¹ for HD⁺. A spectroscopic
dissociation energy `D0` uses the lowest separated neutral atom and ion
as its threshold. Converting it to a molecular total energy also requires
the ionization energy of that neutral fragment (H for H₂⁺, D for HD⁺),
with consistent units and hyperfine conventions. Record errors for each
approximation against its stated reference and check any claimed monotonic
trend using the individual results. At fixed R=2 bohr the leading Dirac
shift lowers the clamped H₂⁺ energy. Both clamped energies already lie
below the finite-mass vibrational ground energy, so this step increases its
absolute deviation from that reference.
[Doran et al., Phys. Rev. Lett. 132, 073001 (2024)](https://doi.org/10.1103/PhysRevLett.132.073001)
[Sprecher et al., Table III](https://research.vu.nl/ws/files/2724782/Sprecher-JCP-2010%20tcm69-186829.pdf)

## 9. Recorded Exceptions & Waivers Ledger

All intentional exceptions to repository defaults are recorded explicitly here and audited against `c_conventions`:

1. **`LP64`/`ILP64` ABI Boundaries:** Internal math kernels, `aim_int`, and public signatures default to `ILP64` (`int64_t`). At external C ABI boundaries (HDF5 `hid_t`/`hsize_t`/`herr_t`, BLAS/LAPACK `LP64` fallback via `AIM_BLAS_INT=AUTO`, `Notcurses`, and `wasm32-wasi`), explicit checked marshaling adapters (`AIM_INT_MAX` overflow checks) translate between `int64_t` and platform `int`/`long`.
2. **Walled-Off Legacy Comparison Module (`aim/legacy.h`):** Legacy QTAIM / Oviedo group interacting quantum atoms (IQA; M. A. Blanco, A. Martín Pendás and E. Francisco, J. Chem. Theory Comput. 1, 1096 (2005)) / Keith–Bader response-style partitioners exist **solely** for literature comparison behind `AIM_ENABLE_LEGACY_LITERATURE=1` and `tests/test_legacy_wall.c`; they are excluded from standard `aim` workflows and never exposed as unflagged AIM predictions.
3. **macOS Compiler Policy (`CMakeLists.txt`):** `APPLE` builds default `CMAKE_C_COMPILER` to `/usr/bin/clang` and `CMAKE_CXX_COMPILER` to `/usr/bin/clang++` before `project(aim ...)` unless explicitly overridden via `-DCMAKE_C_COMPILER=...`. MacPorts/Homebrew/Fink/Nix GNU/Fortran toolchains are restricted to external Fortran QC hosts (`AIM_QC_*`).
4. **Pure C17 + WASI Portability:** Source files avoid POSIX `<strings.h>` (`strncasecmp`) and unguarded `getpid()` so `zig cc -target wasm32-wasi` compiles with zero errors. Only `gen_selector_registry.py`, `gen_ints_reference.py`, and `gen_lebedev.py` exist as Python codegen scripts in `tools/`.
5. **Candidate Green Selectors & Integral Providers:** Live evaluators cover `rho`, `f_of_rho`, `J0_space`, `J0_spacetime`, `rho_prop`, and `gamma_MC` via `aim_selector_source_create`; optional integral backends (`libcint`, `libint2`, `gen1int`) augment internal McMurchie–Davidson integrals (`aim_md_int1e_*`) and basis-agnostic GASSCF active-space selection (`aim_select_gasscf_active_space`).
6. **Flexible `.xyz` & Multifile Input Formats:** `.xyz` parsing accepts 0, 1, 2, or arbitrary comment lines (default Ångström unless `bohr`/`units=au` is flagged in comments) and seeds minimal internal RHF/ROHF calculations cleanly.
7. **Strict Manual Provenance & Out-of-Repo Assets:** `manual/aim_manual_gen.c` + `c_manual_provenance` bind every benchmark table and manual figure to live library execution and SHA-256 digests of `cmake/aim_qc_programs.cmake`, `schemas/selectors.json`, and `include/aim.h`. Large binaries reside externally under `https://ftp.ericcbrown.com/pub/aim/`.
8. **Remote `RelWithDebInfo` Matrix:** Coordinated QC/compiler validation runs with `-DCMAKE_BUILD_TYPE=RelWithDebInfo` on `mac` (`ecbrown@100.75.131.5`, `-j 8`), `nuc` WSL2 `Ubuntu-24.04` (`ecbrown@100.99.253.117`, `-j 4`), and the four BSD KVM VMs (`192.168.122.201..204`, `-j 1`); `mini` (`100.64.4.22`) is recorded offline/out-of-service.
9. **Electric and magnetic response, spin-pure GASSCF, EPR hyperfine, & NMR $J_{AB}$ / ABX spectra:** In the finite-field molecular example compare the raw basin sum against the analytically contracted molecular dipole at the same field. `aim_eval_electric_response` partitions the coupled-perturbed RHF / 1-e electric polarizability tensor using Leibniz–Reynolds moving-IAS cylindrical Fubini surface transport ($\alpha_{\mathrm{IAS},ij}(B) = -\oint_{\partial\Omega_B} (x_i - R_{B,i})\rho_0(\partial x_{\mathrm{IAS}}/\partial\mathcal{E}_j \cdot \mathbf{n}_B)\,dS$) paired with matching 2D IAS conductance Kirchhoff/Hodge flux corrections (`alpha_ct_flux`) so $\sum_B \alpha_{\mathrm{total}}(B) = \alpha_{\mathrm{mol}}$ and per-basin $\alpha_{\mathrm{total}}(B)$ remain origin-invariant on charged ions and multi-attractor (NNA) wavefunctions; the 5-class corpus evaluator (`aim_corpus_*`) benchmarks classic literature cases cleanly against canonical BIE/Zero-ODE and quarantined `--legacy` comparators. `aim_eval_magnetic_response` partitions the restricted Hartree–Fock induced current in London orbitals with coupled first-order orbital response. The analytical molecular current moment is ½∫(r−R_charge)×j′ d³r. Compare it with the sum of the local and interbasin moments and an independent current integration at the same SCF solution. In a finite field-dependent basis, the total energy curvature contains additional basis derivatives. The two observables have separate reference values. Convert the current moment to conventional field atomic units by multiplying by c². Shieldings are in ppm. Open-shell spin densities and correlated singlet references use spin-pure Generalized Active Space SCF (`aim_wfn_run_gasscf`, `aim_wfn_gasscf_from_geometry`) enforcing exact $\langle \hat{S}^2 \rangle = S(S+1)$ without spin contamination, attaching exact active 2-RDMs (`aim_wfn_set_active_2rdm`) and correlated spin-1-RDMs (`aim_wfn_set_spin_1rdm`). `aim_eval_epr_hyperfine` partitions EPR hyperfine $\mathbf{A}_N$ (`FC` via cusp-free Hiller–Sucher–Feinberg solid-angle flux, traceless `SD`, and second-order `PSO`) over real-space zero-flux basins with exact sum closure, while `aim_eval_4c_epr_hyperfine` partitions 4c Dirac probability-current Biot–Savart fields across 4c $J^0$ basins. `aim_eval_nmr_j_coupling` evaluates all Ramsey mechanisms (`DSO`, `PSO`, `FC`, `SD`, and traceless `FC×SD` cross terms, reported as $J_{AB}$ in Hz and isotope-invariant reduced $K_{AB}$ in $10^{19}\,\mathrm{T^2\,J^{-1}}$) on closed-shell RHF (`(A_S - B_S)` singlet and `(A_T + B_T)` triplet CPHF) and closed-shell GASSCF references, partitioned cleanly via real-space `DSO` cubature and symmetric MO-AOM projectors $S_{\mathrm{MO}}^{(C)}$. `aim_solve_nmr_spin_spectrum` and `aim_eval_nmr_abx_molecule` solve exact full-Hilbert-space nuclear-spin Hamiltonians across conserved $M_z$ blocks for A$_2$/AB/AX/ABX/general NMR spectra. `aim_eval_state_interaction` uses a supplied AO transition matrix for a specified pair of states. Its null-matrix fallback constructs an independent-particle frontier transition. Apply the nonrelativistic Kato cusp test to the spherically averaged density at a point Coulomb nucleus. Finite nuclei and ECPs use different operators, and a finite Gaussian AO expansion cannot exactly resolve the point cusp.
10. **MIT Tooling & `v0.0.1` Host Release Scope:** Static linting (`aim_lint`, `.clang-tidy`), Emacs tag generation (`aim_etags` -> `TAGS`, `.dir-locals.el`), and CMake `compile_commands.json` (`clangd`/`eglot`) carry zero GPL dependencies (GNU GLOBAL `gtags` is optional by tool availability; when enabled, CMake refreshes its index automatically). Release `v0.0.1` qualifies standalone AIM. External QC program integration qualification is planned for `v0.0.2`, starting with standard `DIRAC` (`--programs dirac`). Qualification of `DIRAC-NEO` and the four-code NEO comparison follows separately. Full `QTAIM` seed sources remain archived privately on `gitea` (`HEAD` + history + tags) while GitHub and GitLab host only the `QTAIM` public website.
11. **Basin interaction energies (BIE) and reserved names (0.0.2):** The energy partition of `aim` is named
    **basin interaction energies (BIE)**: the intra-basin energy $E_{\mathrm{intra}}(\Omega_b)$ and the inter-basin
    interaction $E_{\mathrm{int}}(\Omega_b,\Omega_c)$, which close to the total energy of the declared operator over
    all basins (nuclear, non-nuclear, ghost or point-charge centred, and the basins of any selector field). "IQA"
    (interacting quantum atoms) names only the literature method of Blanco, Martín Pendás and Francisco, available
    for comparison behind the legacy wall (`--legacy oviedo-iqa`, `AIM_LEGACY_WALL_OVIEDO_IQA`). The narrow
    exception in `new_page_forbidden_substrings_exceptions` permits that citation in the legacy-literature appendix
    and in `include/aim/legacy.h` only. Notation: **BK** denotes Biegler-König natural-flow basin coordinates; **KB**
    denotes Keith–Bader, and the name follows the author order of that work.
12. **Migration from pre-0.0.2 names (host integrators):** writers emit only the new names; readers accept the old
    ones one way, so earlier `.aimh5`, WFX and JSON files still load.

| Before 0.0.2 | From 0.0.2 |
| --- | --- |
| C symbols containing `iqa` / `IQA` (e.g. `aim_4c_iqa_*`, `aim_4c_atom_iqa`, `aim_4c_iqa_report`, `AIM_4C_IQA_*`, `aim_h5_read_iqa_*`, fields `E_IQA`, `V_IQA`, `sum_E_IQA`) | the same names with `bie` / `BIE` (`aim_4c_bie_*`, `aim_4c_atom_bie`, `aim_4c_bie_report`, `AIM_4C_BIE_*`, `aim_h5_read_bie_*`, `E_BIE`, `V_BIE`, `sum_E_BIE`) |
| CLI `--iqa off\|on\|auto`, `--no-iqa`, `--iqa-curvature` | `--bie off\|on\|auto`, `--no-bie`, `--bie-curvature` (the old flags are refused with a message) |
| parameter `basin.iqa_mode` | `basin.bie_mode` |
| AIM-H5 `/aim/iqa`, `/aim/basins/E_IQA`, `/aim/basins/V_IQA`, `has_iqa` | `/aim/bie`, `/aim/basins/E_BIE`, `/aim/basins/V_BIE`, `has_bie` (old names read) |
| WFX `<AIM IQA>`, `<AIM IQA e_intra>` ... `<AIM IQA 4c Report>` | `<AIM BIE>`, `<AIM BIE e_intra>` ... `<AIM BIE 4c Report>` (old tags read) |
| JSON `has_iqa`, `E_IQA`, `V_IQA`, `sum_E_IQA`, `iqa_requested` | `has_bie`, `E_BIE`, `V_BIE`, `sum_E_BIE`, `bie_requested` (old basin keys read) |
| `src/aim_wfx_4c_iqa.c`, `examples/example_h2_iqa.c`, CTest `c_example_h2_iqa` | `src/aim_wfx_4c_bie.c`, `examples/example_h2_bie.c`, `c_example_h2_bie` |
| `examples/example_bader_keith_revisited.c`, CTest `c_example_bader_keith_revisited` | `examples/example_keith_bader_revisited.c`, `c_example_keith_bader_revisited` |
| `tests/test_bader_keith_oviedo_corpus.c`, CTests `c_bader_keith_oviedo_corpus[_hosted]` | `tests/test_keith_bader_oviedo_corpus.c`, `c_keith_bader_oviedo_corpus[_hosted]` |
| legacy literature names `--legacy oviedo-iqa`, `AIM_LEGACY_WALL_OVIEDO_IQA`, AIM-H5 `/aim/legacy/oviedo_iqa` | unchanged |
