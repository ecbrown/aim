# AIM Authoritative Conventions, Seven Principles, & AIM-WFX-3.0 Standard

Every C17 translation unit, public header, Wolfram Language 15 package, out-of-source evaluated Wolfram Notebook, CTest target, standalone example, DIRAC wavefunction exporter, scene file, and HTML article in `AIM` consults this single document as the authoritative specification for architectural principles, units, signs, basis orderings, wavefunction file formats (`.wfn`, `Wide-WFN`, and `AIM-WFX-3.0`), linear-algebra fallback tiers, periodic-crystal topology, and language boundaries.

---

## 1. Triple-Stack Architecture & Three-Tier Linear Algebra

1. **Stack 1 — Portable ISO C17 (`include/aim.h` + `include/aim/*.h`, modular `src/*.c`, and amalgamated `build/amalgamation/{aim.h,aim.c}`):**
   - Compiled strictly under `-std=c17 -Werror=vla` on `gcc`, `clang`, `AppleClang`, and `icx`, and `/std:c17` on `MSVC` across Windows, Linux, macOS, FreeBSD, OpenBSD, and NetBSD.
   - Zero variable-length arrays (`VLA`), zero C99 `_Complex` / `<complex.h>`, zero C11 `<threads.h>`, and zero mutable global or file-scope state. Source and header filenames in `include/`, `src/`, `tests/`, and `examples/` are strictly lowercase with zero case-insensitive filename collisions.
   - Modular source files in `src/` compile into `libaim` (`SHARED`) and `libaim_static` (`STATIC`), while a pure-CMake amalgamation target (`tools/amalgamate_aim.cmake`) emits a single drop-in `aim.h` + `aim.c` pair inside `${CMAKE_BINARY_DIR}/amalgamation/` for one-file embedding into external quantum-chemistry codes.
   - Parallel execution supports four backends via opaque `aim_ctx`: `AIM_EXEC_SERIAL` (`0`), `AIM_EXEC_OPENMP` (`1`), `AIM_EXEC_OSTHREAD` (`2`, `_WIN32` threads on Windows and `pthread` on POSIX), and `AIM_EXEC_CUSTOM` (`3`, caller-provided `aim_executor_fn` callback, which calls the body for disjoint ranges within `[0, n_items)` that together cover every item once and returns after all of them have returned; the library does not check the ranges). A worker of `aim_eval_density_batch` or `aim_eval_maxwell_fields_batch` that cannot allocate its scratch makes the call return `AIM_ERR_NOMEM`, never `AIM_OK` with points left unwritten; `aim_ias_gauss_maxwell_zero_ode` passes that status on from each of its requests.
2. **Stack 2 — Wolfram Language 15 Native (`wolfram/AIM.wl`):**
   - Pointer-free mathematical reference implementation and arbitrary-precision (`WorkingPrecision -> 50`) oracle mirroring `aim.h` function for function.
   - Enforces the 4-seat `WolframKernel` license cap via CTest `RESOURCE_GROUPS` (`wolfram_seats:1`) and `wolfram/run_seat_guarded_wolfram.sh`.
3. **Stack 3 — Wolfram Language 15 Calling C (`wolfram/AIMC.wl` & Out-of-Source `.nb`):**
   - Binds `libaim` directly via WL15 `ForeignFunctionLoad` against the public `aim.h` ABI with zero Wolfram SDK headers inside C sources.
   - Generates, evaluates, and verifies `${CMAKE_BINARY_DIR}/notebooks/AIM_Reference.nb` strictly in the out-of-source CMake build directory (**never** in git source folders).
4. **Strict Language Gate & Approved Host Adapters:**
   - Official library code, bindings, tests, and examples inside `AIM` use **only** ISO C17 and Wolfram Language 15 (`C17`, `WL15 Native`, `WL15 Calling C`). No other programming languages may be introduced into `AIM` library implementations, bindings, tests, or examples without explicit maintainer approval.
   - **All committed general-purpose code (maintainer, 2026-12-11):** commit only C17 and WL15. Python may be used
     while developing, but none is committed. The website's browser JavaScript and the build's shell scripts and CMake
     files are outside this rule. The existing Python under `tools/` (site build, upload, packers, verifiers, reference
     generators) is ported to C17 or WL15 over time and, until then, changed only to keep it working.
   - **Approved exceptions (maintainer, 2026-12-04):** (a) Lean proofs, in `lean/` only, under `lean/STANDARD.md`; they
     are never part of the library, its bindings, examples or build. (b) Python scripts under `tools/` that generate
     reference values for tests; superseded on 2026-12-11 by the rule above, so the existing ones are ported too.
   - **Approved External Host Quantum-Chemistry Integrations (`sync_host_amalgamation`):** Four external quantum-chemistry packages embed and link the CMake-generated single-file amalgamation (`aim.h` + `aim.c`) directly in-process via thin host input adapters (`aim_wfn_create_raw_prims` / `aim_wfn_create_gto` / `aim_crystal_*`), eliminating mandatory disk I/O while maintaining exact bit-parity with `AIM-WFX-3.0` file interchange:
     1. **`DIRAC`** (`src/aim/{aim.h,aim.c}` + `iso_c_binding` `src/prp/aim_dirac_bridge.F90`, invoked via `.AIM` under `**PROPERTIES` alongside `.WFX`);
     2. **`Dalton`** (`DALTON/aim/{aim.h,aim.c}` + `iso_c_binding` inside `**AIM` via `.AIM` / `.IQA3D` even when `.NOWFX` is active, alongside `.WFX`);
     3. **`OpenMolcas`** (`src/aim_util/{aim.h,aim.c,aim_molcas_bridge.F90}`, invoked in-memory from `RASSCF` `KR-SA-GASSCF` via `KRQTaim` and `RASSI` via `AIM` / `MOLCAS_AIM`, alongside `KRWFx` / `WFXExport`);
     4. **`PySCF`** (`pyscf/lib/aim/{aim.h,aim.c}` built into `libaim.so` + `pyscf.aim` supporting raw `Mole`/`Cell` geometry Auto-mode calls, `SCF`, `FCI`, `CASSCF`/`KRGASSCF`, `X2C`/`4c`, and `pyscf.pbc` solids, alongside `pyscf.tools.wfx_format`).
5. **Three-Tier BLAS / LAPACK `#ifdef` Contract (`src/aim_linalg.c`):**
   - **Tier 1 (`AIM_LINALG_SYSTEM`, `-DAIM_USE_SYSTEM_BLAS=ON`):** Links host `OpenBLAS`, `Intel MKL`, `Apple Accelerate`, or system `BLAS`/`LAPACK`, clamping inner BLAS threads to `1` inside outer `AIM` parallel regions so zero oversubscription occurs.
   - **Tier 2 (`AIM_LINALG_FETCH`, `-DAIM_FETCH_LAPACK=ON`):** Optional CMake `FetchContent` build of `Reference-LAPACK` when a Fortran compiler is available (falling back cleanly to Tier 3 on pure-C toolchains such as `MSVC`).
   - **Tier 3 (`AIM_LINALG_INTERNAL`, always compiled in and forced under `-DAIM_FORCE_INTERNAL_MATHLIB=1`):** Self-contained pure-C17 linear-algebra kernel providing cache-tiled `dgemm`, Cholesky (`dpotrf`), pivoted LU (`dgesv`), Householder tridiagonalization + implicit QL/QR symmetric eigensolver (`dsyev`), real-$2\times 2$-block Hermitian eigensolver, real-$4\times 4$-block quaternion Kramers eigensolver (zero `_Complex`), and diagonally preconditioned Block Davidson. Every CTest run executes a dedicated target compiled with `-DAIM_FORCE_INTERNAL_MATHLIB=1` so the internal fallback never bit-rots.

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
   - **Molecular scope:** the legacy atom-grid API and the default BK API remain C1. The explicit
     `aim_integrate_density_basins_flow_sym` path can project only the exactly certified subgroup of centered signed
     coordinate permutations. Its certificate requires closure of the one-primitive-per-AO basis, active centers,
     equal-occupation and equal-spin scalar/spinor channels, and EDF terms. It projects basin rows only after the
     searched attractors form complete unique orbits; otherwise it computes all listed basins in C1. A representative
     fixed by one or two coordinate mirrors may use a hemisphere or quarter-sphere angular sector. The projection
     copies scalar basin integrals and transforms the Cartesian dipole as a vector. Currents and tensor fields require
     their own invariance checks. Crystals keep the octant rule and torus topology only where the cubic group maps the lattice,
     atoms, and k set (including weights and occupations) onto themselves, and constructors refuse cells whose lattice
     sums would be cut short or whose constants are not positive finite numbers, without substituting a default cell.
     In 1.6.0 and 1.7.0 a symmetry was accepted after the density agreed at two points near the nuclei, which could copy
     one atom onto an inequivalent one.
2. **Principle 2 — Analytic Derivatives and Analytic Integrals Over Finite Differences and Quadrature:**
   - Spatial derivatives of the basis functions (orders `0..6`, `aim_eval_ao_jet`, Section 4.5), of the densities of molecular and two-component handles (orders `0..2` in batches, `0..6` judged at one point, `aim_eval_density_jet`, Section 4.6) and of periodic densities (orders `0..2`), McMurchie–Davidson 1-electron ($S, T, V_{\mathrm{ne}}, V_{\mathrm{EDF}}$) and 2-electron ($(\mu\nu|\kappa\lambda)$, $\varphi_e$, $𝐄_e$, $𝐄_\nu$) Gaussian integrals, Melnikov zero-flux surface transport derivatives, and `KS/KR-SA-GASSCF` Z-vector orbital-response gradients are evaluated analytically. Finite differences are permitted solely inside validation tests.
3. **Principle 3 — Pure Functions With Zero Side Effects:**
   - Wavefunction, crystal, and symmetry handles are immutable after construction (`const aim_wfn *`, `const aim_crystal *`). Kernels perform zero hidden I/O, mutate zero global state, and write strictly into caller-supplied output structs/arrays.
4. **Principle 4 — Bit-Deterministic Parallelism:**
   - Parallel basin, surface, and integral reductions accumulate in fixed deterministic index order so `1`-thread serial, `OpenMP`, native OS threads, and custom host thread-pool runs produce identical IEEE-754 results.
5. **Principle 5 — Unforced Physical Honesty:**
   - Implementations always report raw unforced basin populations $N(Ω_A)$, raw closure residual $\sum_A N(Ω_A) - N$, raw per-atom regional Lagrangian $L(Ω_A) = K(Ω_A) - G(Ω_A)$, raw `IQA` energy closure $\sum_A E_{\mathrm{IQA}}(Ω_A) - E$, and raw Morse–Poincaré–Hopf alternating sums ($\chi(\mathbb{R}^3) = n - b + r - c = 1$ for isolated molecules; $\chi(\mathbb{T}^3) = n - b + r - c = 0$ on periodic 3-tori). Post-hoc rescaling or residual zeroing is strictly forbidden.
   - The sum of the critical-point search is that of the points at or above its density floor. When the superlevel set $\rho \ge$ `rho_floor` is compact (the density is below `rho_floor` outside a box), with all of its critical points listed and none degenerate, the sum is the Euler characteristic of the region $\rho \ge$ `rho_floor`, which is $1$ when that region is a ball. A density with zero surfaces, as one orbital that a diffuse basis makes change sign far out, splits the region: H$_2^+$ in aug-cc-pVQZ has maxima of $5.5\times10^{-10}$ beyond a closed zero surface, the region $\rho \ge 10^{-10}$ is three balls and the sum is $3$ (a floor of $10^{-9}$ gives the molecule alone and $1$). `AIM_CPS_SEPARATE_REGIONS` (new in 1.11.0) says that no listed bond point joins all the listed maxima into one region, and `aim_cp_regions` numbers the regions by following rising paths from each listed bond point at or above the floor to the maxima; each path is followed for at most `4000` steps of at most `0.3` bohr, so a maximum more than about `1200` bohr along a path is not joined, in which case `AIM_CPS_SEPARATE_REGIONS` is set and `aim_cp_regions` returns `AIM_ERR_CONVERGE`. Separate regions may also mean that a bond point is missing, or that a path from one reached no listed maximum for another reason (the search also stops paths at its box): such a path joins nothing, and `aim_cp_regions` returns `AIM_ERR_CONVERGE` for it. The Wolfram native reference has no mirror of the search or of the regions.
   - The critical-point flag `local_test_passed` (flat and Wolfram forms likewise) reports a contraction test sampled at 27 points of a small box. It is not an interval enclosure, not a proof and says nothing about completeness. No deprecated `certified` union member is kept on `aim_cp` (`local_test_passed` is the canonical field). `krawczyk_radius` is `-1` unless the test passed, and a refinement that does not converge returns `AIM_ERR_CONVERGE`.
6. **Principle 6 — Scale-Relative Conditioning and Analytical Cliff Regularizers:**
   - All numerical rank, Löwdin canonical-orthogonality, and Sylvester-inertia thresholds scale with the matrix spectral norm (`tol * s_max`, with an explicit zero-norm branch; never unit `Max[1.0, ...]` floors). Near physical singularities—point-Dirac Coulomb horizons ($\lambda_C = 1/c$), conical intersections (`SA-GASSCF` + Z-vector), and linear-molecule / spherical axes—analytical regularizers and singularity-free Maxwell–Hobson / quaternion representations are used.
7. **Principle 7 — Exact Telescopic `ℒ_chem -> ℒ_BO` Limit Recovery:**
   - Taking $c \to \infty$, nuclear masses $M_a \to \infty$, external fields $𝐄, 𝐁, 𝐀 \to 𝟎$, and unit-cell period $L \to \infty$ recovers clamped-nucleus Born–Oppenheimer AIM and local 3D punctured-Maxwell `IQA` continuously to machine precision.

---

## 3. Units, Fundamental Constants, Signs, & Punctured-Maxwell `IQA`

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
- **Local 3D Punctured-Maxwell `IQA`:** With regular field $𝐄_{\mathrm{reg},A}(𝐫) = \sum_{B \neq A} 𝐄_B^{\mathrm{nuc}}(𝐫) + 𝐄_e(𝐫)$ inside punctured basin $Ω_A \setminus B_\varepsilon(𝐑_A)$,

$$
V_{\mathrm{IQA}}(Ω_A) = (8\pi)^{-1} \int_{Ω_A} \left[ 2\,𝐄_A^{\mathrm{nuc}}\cdot𝐄_{\mathrm{reg},A} + |𝐄_{\mathrm{reg},A}|^2 - \sum_{B \neq A} |𝐄_B^{\mathrm{nuc}}|^2 + \sum_\nu \lambda_\nu |𝐄_\nu|^2 \right] d^3𝐫
$$

  and $E_{\mathrm{IQA}}(Ω_A) = T(Ω_A) + V_{\mathrm{IQA}}(Ω_A)$ with outward basin normal $𝐧_A$ satisfying $V_{\mathrm{IQA}}(Ω_A) = V_{\mathrm{pot}}(Ω_A) - \Delta V_{\mathrm{surf}}(Ω_A)$ and $\sum_A E_{\mathrm{IQA}}(Ω_A) = E_{\mathrm{BO}}$ at all geometries.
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

The last row above describes the file format only: the density code is limited to $\ell_x + \ell_y + \ell_z \le 6$ for every primitive that carries density, and the `.wfx` loader refuses explicit exponents above that. `aim_wfn_create_raw_prims` also accepts totals 7 and 8 on primitives that no occupied orbital uses, for the integral engine.

- **Automatic Overlap Orthonormality & Third-Party Permutation Guard:** Because external quantum-chemistry packages (`Gaussian`, `ORCA`, `GAMESS`, `Molden`, `PySCF`) differ in Cartesian `f/g/h` ordering and axial vs off-diagonal primitive normalization when exporting `.wfn`/`.wfx`, `aim_wfn_load_file` computes the analytic primitive overlap matrix $S^{\mathrm{prim}}$ immediately upon load and checks $\varepsilon_{\mathrm{ovlp}} = \max_{p,q} |(C^{\mathrm{MO}}\,S^{\mathrm{prim}}\,C^{\mathrm{MO}\dagger})_{pq} - \delta_{pq}|$. If $\varepsilon_{\mathrm{ovlp}} > 10^{-6}$ and shells with $\ell \ge 3$ are present, the loader tests known third-party shell permutations (`lexicographic`, `Molden`, `ORCA` norm) and reports or repairs the exact mismatch transparently.

- **Scalar wavefunction loader scope:** `aim_wfn` loading returns `AIM_ERR_UNSUPPORTED` for a `.wfx` with four-component spinor blocks, which require both large and small components. Two-component spinor files load for the one-particle density and `G`. The exchange cumulant is $\lambda_{pq} = -(n_{p\alpha} n_{q\alpha} + n_{p\beta} n_{q\beta})$ of one determinant, computed only when the occupations, `<Molecular Orbital Spin Types>` and the alpha and beta electron counts fix it: closed shells, one unlabelled singly occupied orbital, or orbitals of known spin. Otherwise (fractional occupations without `<Active 2-RDMs>`, several singly occupied orbitals without spins as in an open-shell `.wfn`, unreadable `<Active 2-RDMs>`, spinor files other than spin-free closed shells or spin-free with readable `<Active 2-RDMs>`, spinor channel rows, orbitals not orthonormal within a spin to $10^{-3}$) the handle is `AIM_XC_UNAVAILABLE` and every IQA request returns `AIM_ERR_UNSUPPORTED`. One-electron states keep the exact cumulant $\lambda = -1$. The scalar loader treats labels `4C...`, `SF-DYALL` and `<Relativistic4cSpinorBlocks>` as four-component. In spin-free X2C files `G` and `E_IQA` use non-relativistic operators, so `E_IQA` is not the source energy.
- **Selected four-component density:** `aim_wfx_4c_density_load_state` selects a full complex Kramers 1-RDM by file-local ordinal and density-kind token. The distinct handle contracts that matrix with both large and small spinor coefficients to evaluate $J_e^0=\psi^\dagger\psi$ and its Cartesian gradient and Hessian. It supplies a `aim_density_source` for critical-point search. The handle reports native root and symmetry when the file provides matching COSCI provenance. Source energy and relativistic kinetic and pair observables require their own operators and data.
- **Completeness:** every block the loader reads must hold exactly the declared number of finite values and be closed; `.wfn` needs `END DATA`, extended `.wfx` needs `<End of WFX File>`, and the electron count must match `<Number of Electrons>` to $10^{-3}$; otherwise `AIM_ERR_PARSE`. An `<Active 2-RDMs>` section must have $n_{act}^4$ finite values, trace $N_{act}(N_{act}-1)$ (or half) to $10^{-6}$, and every other orbital at 0 or 2; otherwise the handle is unavailable. A writer that cannot store a handle's pair density says so (`<AIM Pair Density Unavailable>`, or a `AIM PAIR_DENSITY UNAVAILABLE` line after `END DATA`) and the loader withholds.

### 4.3 Classic `.wfn` and Arbitrary-Width Free-Form `Wide-WFN`

`AIM` reads and writes both:
1. **Classic AIMPAC / Gaussian `.wfn`:** Fixed-column records (`GAUSSIAN`, `CENTRE ASSIGNMENTS` `20I3`, `TYPE ASSIGNMENTS` `20I3`, `EXPONENTS` `5D14.7`, `MO` header + `5D15.8` coefficients, accepting `D`/`d`/`E`/`e` exponents).
2. **Free-Form `Wide-WFN` (`.wwfn` or `.wfn` beginning with `WIDE WFN` or whitespace-delimited counts):** Replaces fixed `I3`/`I5` Fortran columns (which overflow to `***` past `999` nuclei or `99999` primitives) with arbitrary-width whitespace-separated integers and full IEEE-754 `ES24.16` reals, supporting Keith types `1..84` and optional trailing `END DATA` extended blocks.

### 4.4 `AIM-WFX-3.0` Extended Tags

`AIM-WFX-3.0` is the common molecular wavefunction interchange format for the project. It retains the ordinary
WFX data described by Todd Keith and supports legacy `PGA-WFX-2.0` tags where the reader implements their
representation. The extensions below include schema proposals. Reader support and coverage by host and state
follow the evidence in [HOST_SYNC_SPEC.md](HOST_SYNC_SPEC.md).

1. **Header & Contract:** `<AIM Extended WFX Version>` (`AIM-WFX-3.0 <Producer>`, backward-compatible with `<PGA Extended WFX Version> PGA-WFX-2.0`).
2. **Contracted Spherical / High-Shell Basis:** `<Native Spherical Shells>` (contracted `cart=0` shells with exact `m = -l..+l` coefficients) and `<Primitive Exponents Lx Ly Lz>` (explicit $(\ell_x,\ell_y,\ell_z)$ triples for $\ell \ge 5$).
3. **Symmetry & Group Projection:** `<Symmetry and Projection Group>` (point or space group name, Schoenflies/Hermann–Mauguin + Hall/IT number `1..230`, group order $|G|$, $3\times 3$ rotation-reflection matrices + fractional/Cartesian translations, and `C1_DESYMMETRIZED` vs `IRREDUCIBLE_WEDGE` storage flag).
4. **Multireference `KS/KR-SA-GASSCF(8)` & Coupled-State RDMs:**
   - `<Extended MO Count>` and `<Extended MO Primitive Coefficients>` (complete orthonormal active + virtual MO/NO basis);
   - `<GAS Subspace Specification>` ($N_{\mathrm{GAS}} \le 8$, inactive shells, min/max cumulative electron bounds per GAS subspace) and `<KR-SA-GASSCF Convergence>`;
   - `<State Ensemble Metadata>` ($N_{\mathrm{roots}}$, spin/Kramers irrep, ensemble weight $w_I$, total energy $E_I$, state label);
   - `<State Specific 1-RDMs>` (`CI_UNRELAXED` for expectation values and `ZVEC_RELAXED` Lagrange-multiplier response 1-RDMs for analytic gradients and relaxed dipoles);
   - `<Transition 1-RDMs>` ($\gamma^{I \leftarrow J}$ for state-interaction transition moments and laser control) and `<Nonadiabatic Derivative Couplings>` ($\langle \Psi_I | \partial/\partial 𝐑_A | \Psi_J \rangle$);
   - `<Active Space 2-RDM>` and `<Cumulant Modes>` (exact pair density $\Gamma_{pqrs}$ and spectral modes $(\lambda_\nu, M_\nu)$ for correlated 3D `IQA` and delocalization indices).
   - For supported scalar and two-component files, `aim_wfn_load_wfx_state` selects a unique `<RDM Block>` by its positive WFX ordinal and `CI_UNRELAXED` or `ZVEC_RELAXED` kind. `aim_wfn_get_wfx_state` reports the block that supplied the loaded 1-RDM. The ordinal is local to the WFX file. A verified result records the solver's root and symmetry through the producer's native state record and the WFX digest.
   - With a selected expectation 1-RDM, the loader accepts active pair data when the `<2RDM Block>` ordinal agrees. A multi-electron response 1-RDM leaves pair-density observables unavailable. The ordinary loader uses the first `ZVEC_RELAXED` block when present and otherwise the first `CI_UNRELAXED` block.
5. **Relativistic 4-Component Dirac & 2-Component `X2C` Blocks:**
   - `<Relativistic 4c and X2C Spinor Blocks>` containing `<Relativistic Hamiltonian>` (`4C_DC`, `4C_DCB`, `4C_DCG`, `X2C`, `LEVY_LEBLOND`, and $c_{\mathrm{au}}$), `<Nuclear Charge Distribution>` (`POINT` or Visscher–Dyall `GAUSSIAN`) and `<Nuclear Gaussian Exponents>` ($\zeta_A$ in bohr$^{-2}$), `<Small Component Primitive Count/Centers/Types/Exponents>`, `<Kramers Symmetry Mode>` (`KR` or `KU`), `<Kramers Spinor Quaternion Coefficients>` (`Q0 Q1 Q2 Q3` without complex numbers), `<Kramers State Specific Spinor 1-RDMs>` (`<KRDM Block>` `CI_UNRELAXED` & `ZVEC_RELAXED`), `<Kramers Transition Spinor 1-RDMs>` (`<KTDM Block>`), `<Kramers State Specific Active 2-RDMs>` (`<K2RDM Block>`), and `<Relativistic Density Invariants Summary>` ($\int \psi^\dagger\psi$, $\int \bar{\psi}\psi$, $\rho_L$, $\rho_S$).
6. **External & Quantized Electromagnetic Fields:**
   - `<External Electromagnetic Fields>` specifying static electric field $𝐄_0$, static magnetic induction $𝐁_0$, gauge origin $𝐑_G$ / London GIAO phase flag, time-dependent pulse envelope parameters $(\omega, 𝐄_{\mathrm{amp}}, \phi_{\mathrm{CEP}}, \tau)$, excluded Aharonov–Bohm flux-line axis & $\Phi/\Phi_0$, and cavity QED mode $(\omega_{\mathrm{cav}}, \boldsymbol{\lambda}_{\mathrm{cav}}, n_{\mathrm{photon}})$.
7. **Non-Born–Oppenheimer Rovibronic Multi-Species Quantum Matter:**
   - `<Non-BO Quantum Species>` listing every quantum nuclear species ($a = 1 \dots N_{\mathrm{sp}}$: isotope symbol, mass $M_a/m_e$, charge $Z_a$, spin $I_a$, boson/fermion statistics, basis centers/types/exponents, intraspecies 1-RDM $\Gamma_a$, and electron–nuclear correlation 2-RDM $\Gamma_{ea}$ for full rovibronic `HD`, `H₂`, `HD⁺`, and muonic systems).
8. **ECPs, `<EDF>` Core Electron Densities, PAW, & Muffin-Tin Reconstruction:**
   - Standard AIMAll `<Number of EDF Primitives>`, `<EDF Primitive Centers/Types/Exponents/Coefficients>` for inner-shell electron density restoration, plus `<Pseudopotential and Core Reconstruction>` (`SEMILOCAL_ECP`, `PAW_AUGMENTATION`, or `MUFFIN_TIN_SPHERE` with $Z_{\mathrm{core},A}$, $R_{\mathrm{MT},A}$, and radial all-electron minus pseudo grids) so topological `(3,-3)` nuclear attractors and punctured-Maxwell core fields remain intact.
9. **Periodic Solids, Surfaces, & Monkhorst–Pack / Plane-Wave Wavefunctions:**
   - `<Periodic Lattice and Reciprocal Grid>`: periodicity dimension $d \in \{0,1,2,3\}$ (`0` molecule, `1` polymer/wire, `2` slab/interface, `3` bulk crystal), Bravais lattice code (`cP, cI, cF, hP, hR, tP, tI, oP, oC, oI, oF, mP, mC, aP`), space group `1..230`, primitive lattice vectors $𝐚_1, 𝐚_2, 𝐚_3$ in bohr, Monkhorst–Pack mesh $(N_1, N_2, N_3)$ and shift $(s_1, s_2, s_3)$, irreducible $𝐤$-points $(𝐤_j, w_j)$, Bloch crystal-orbital coefficients (or plane-wave cutoff $E_{\mathrm{cut}}$ + reciprocal $𝐆$-vectors), and Ewald convergence parameter $\eta_{\mathrm{Ewald}}$ for conditional neutral-cell Coulomb sums.

### 4.5 Jets of the Basis Functions (`aim_eval_ao_jet`)

`ao_out[comp * nao + mu]` for `comp < AIM_AO_JET_NCOMP(d)` at derivative order $d = 0 \dots 6$ (`AIM_AO_JET_MAX_ORDER`). Components are ordered by total order, then by the power of $\partial/\partial x$ descending, then of $\partial/\partial y$ descending:

`value; x, y, z; xx, xy, xz, yy, yz, zz; xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz; ...`

so that $\partial_x^{l_x} \partial_y^{l_y} \partial_z^{l_z}$ is component `AIM_AO_JET_INDEX(lx, ly, lz)` $= n(n+1)(n+2)/6 + (l_y+l_z)(l_y+l_z+1)/2 + l_z$ with $n = l_x+l_y+l_z$. Orders 0 to 2 are computed by the same expressions whatever order is asked for (the same bits under the floating-point model of Section 4.6). Orders 3 to 6 (new in 1.11.0) take, per axis, Leibniz's rule over $x^k$ and the derivatives of the Gaussian, $g_0 = e^{-\alpha x^2}$, $g_1 = -2\alpha x\, g_0$, $g_{m+1} = -2\alpha\,(x\, g_m + m\, g_{m-1})$. The function makes no precision judgment. The Wolfram native reference mirrors orders 0 to 2 only: `aimEvalAOJet`, `aimEvalDensityPoint` and `aimEvalDensityBatch` return a `Failure["DerivativeOrder"]` for any other order.

### 4.6 Judged Density Derivatives (`aim_eval_density_jet`)

At one point, for a molecular or two-component handle: the density $\rho = \sum_i n_i |\psi_i|^2$ with its `<EDF>` core densities, and its derivatives to order $d = 0 \dots 6$ in the component order of Section 4.5. Orders 0 to 2 are the bits of `aim_eval_density_batch`, which makes no judgment and cannot see cancellation across orbital coefficients (a `.wfn` or `.wfx` density can lose every digit there). Like that function, it leaves out orbitals whose occupation is exactly zero, which add nothing, from the value and from the bound alike. Periodic handles have no such function.

**Floating-point model.** The identities of bits (orders 0 to 2 as the batch; every order, and its bit in `imprecise_out`, the same whatever order is asked) need floating point evaluated expression by expression: ISO mode (`-std=c17`) with contraction off or within expressions, as gcc `-std=c17` and clang do by default. A build that contracts across statements, such as gcc in gnu17 mode with `-march=native` (where `-ffp-contract=fast` is the default), can give values that depend on the order asked for: compile the library or its amalgamation with `-ffp-contract=off`. icx defaults to `-fp-model=fast`, which also reassociates; the library's sources set `#pragma float_control(precise, on)` under icx, so the single-file copy is precise at a host's default flags too, and the CMake build passes `-fp-model=precise` as well.

**Bound.** With $u = $ `DBL_EPSILON`$/2$:

1. A basis-function derivative of total order $n$: each term of weight $w$, exponent $\alpha$, powers of sum $l$ and distance $d$ from its center is charged $u\,|w|\,b\,(4\alpha d^2 + 5n + 2l + 40)$, $b$ the product of its three one-dimensional factors with every term taken in absolute value, and each addition over terms $u\,|\text{partial sum}|$.
2. An orbital derivative, from the basis-function bounds $\epsilon_\mu$ and values $v_\mu$: $\delta = \sum_\mu |C_\mu| \epsilon_\mu + u \sum_\mu (|C_\mu v_\mu| + |\text{partial sum}|)$.
3. The product rule $D_a = \sum_i n_i s_{i,a}$, $s_{i,a} = \sum_{b \le a} \binom{a}{b} \psi_{i,b}\, \psi_{i,a-b}$:
$$E_a = \sum_i |n_i| \sum_{b \le a} \binom{a}{b} \big[ \delta_b (|\psi_{a-b}| + \delta_{a-b}) + |\psi_b|\, \delta_{a-b} \big] + u \sum_i |n_i| \sum_{b \le a} \Big( 2 \binom{a}{b} |\psi_b \psi_{a-b}| + |\text{partial } s_{i,a}| \Big) + u \sum_i \big( |n_i s_{i,a}| + |\text{partial } D_a| \big)$$
and each core-density term adds its charge of item 1 and $u\,|\text{partial } D_a|$.

$E_a$ bounds $|D_a - \text{exact}|$ to first order in $u$, for IEEE double rounded to nearest, libm `exp` and `pow` within 1 ulp, and the stored weights, exponents, coefficients, occupations, centers and coordinates taken as exact; fused multiply-adds only remove roundings. It is conservative and can mark an order whose digits are kept. **Underflow is not in $E_a$.** A term whose exponential, or the product of the three, underflows is wrong by less than $10^{-250}$ while $|w|\,P < 2\times10^{57}$, $P$ its polynomial factors with the exponential set to 1 (the independent review found $|\text{error}| \le u B + 10^{-250}$ for normalized shells to $\alpha = 10^{10}$ and $l = 6$, weights to $2.8\times10^{38}$); through the contraction and the product rule it reaches the density multiplied by about $2 \sum_i |n_i \psi_i| \sum_\mu |C_{i\mu}|$. A term with $\alpha d^2 > 2000$ is below the double range and is left out.

**Estimate.** `estimate_out` takes the same sums with $\alpha d^2 + 2$ in place of the factor of item 1 and without the $\delta\,\delta$ product. It is **not a bound**: basis-function errors exceed it by up to 3.30 times (the independent review; 3.29 in its re-check), and density errors by up to 2.28 (the review of this function, random shells to $l = 6$; 2.01 on its test files).

**Criterion.** The size of order $n$ is the Frobenius norm of its derivative tensor, $T_n = \sqrt{\sum_{|a| = n} \frac{n!}{a_x!\,a_y!\,a_z!} D_a^2}$. Order $n$ is **imprecise** when some derivative of order $n$ or its bound is not finite, or some $E_a$ exceeds both $\sqrt{\text{DBL\_EPSILON}}\, J_n$ and $10^{-250}$ (`AIM_DENSITY_JET_FLOOR`). The size judged against is $J_n = T_n$, except for an order that **vanishes as a whole**, $T_n \le \lVert E_n \rVert$ (the same norm of its bounds, which every order that is exactly zero satisfies): then $J_n = \max(T_n,\, T_m \ell^{\,m-n})$ over the higher orders $m \le 6$ that are not imprecise against their own size, $\ell = 10^{-3}$ bohr (`AIM_DENSITY_JET_LENGTH`). So the exact zeros at a critical point, an inversion center or a node pass, and so do components that symmetry zeroes while others of their order do not vanish; an order that is resolvably not zero is judged against itself, so beside a critical point, where the gradient is small but real, it can be imprecise. Order 6 has no higher order. The higher orders are evaluated whenever an order needs them, so a bit does not depend on the order asked for. In an order not marked, every error is at most $\max(\sqrt{\text{DBL\_EPSILON}}\, J_n,\, 10^{-250})$, underflow apart.

**Status.** `AIM_OK`, or `AIM_ERR_PRECISION` ($-9$) with every output written when some order up to $d$ is imprecise; bit $n$ of `imprecise_out` names it.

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
   9. `/approx_density` ("cartoon" `aim_multipole_approx_density` Becke solid-harmonic radial cubic-spline surrogate: `centers_bohr`, `n_nodes`, `t_offsets`, `t_nodes`, `spline_coeffs`, `tail_kappa`, plus optional `cartoon_cps/` and superlevel `persistence/` merge tree),
   10. `/aim` (self-contained calculation project container holding `status`, `engine_version`, `wall_time_sec`, `has_topology`, `has_basins`, `has_iqa`, `has_debug`, `has_result_v1`, plus subgroups `topology/`, `basins/`, `iqa/`, `debug/{traced_paths,cp_search,basin_integration}`, `contours/`, `arrays/`, `result_v1/`),
   11. `/metadata`, 12. `/trajectory`, 13. `/response`, 14. `/wfx_passthrough`.
   *(See details for groups 1–8 below:)*
   1. `/geometry` (`n_atoms`, `atomic_numbers`, `nuclear_charges`, `coordinates_bohr`, optional `nuclear_gaussian_exponents`, `nuclear_velocities_au`, `real_*` for ghost/BQ separation).
   2. `/system` (`net_charge`, `n_electrons`, `n_alpha_electrons`, `n_beta_electrons`, `multiplicity`, `energy_hartree`, `virial_ratio`, `keywords`, `model`, `is_four_component`, `is_spinor`, `is_spin_free`, `c_au`, `xc_tier`, `xc_trunc_residual`, `horizon_lambda_c`, `pair_density_unavailable`, `no_exchange`).
   3. `/basis` with dual basis representation per electronic/auxiliary sector (`electronic_scalar`, or `electronic_large` + `electronic_small` for 4c/X2C, plus optional `edf`):
      - `unrolled_primitives` (**required** in `v1.0`: `n_primitives`, 0-based `center_index` `[N_p]`, explicit 1D `lx` `[N_p]`, `ly` `[N_p]`, `lz` `[N_p]`, and `exponents` `[N_p]`, plus `coefficients` `[N_edf]` for `edf`; **no** Keith integer type codes or 2D `lmn` arrays inside `.aimh5`, so high-$\ell$ Keith ordering is unfurled strictly at `.wfx` import/export boundaries), consumed directly by existing GTO/Hermite kernels;
      - `contracted_shells` (**optional** in `v1.0`: `n_shells`, `harmonics`, 0-based `center_index`, `angular_momentum`, `n_primitives_per_shell`, `n_contracted_per_shell`, `exponents`, `contraction_coefficients`, offsets, and optional AO-to-primitive map), populated by contracted hosts (e.g., DIRAC `/input/aobasis/{3,4}`).
   4. `/orbitals` (scalar/2c `mo_count`, `occupations`, `energies_hartree`, `spin_types`, `prim_coeffs_re`, optional `prim_coeffs_im`, `extended_*`; 4c `n_spinors`, `n_kramers_pairs`, `spinor_basis/` with `pair_index`, `kramers_partner`, `energies_hartree`, `occupations`, `shell_class`, `large_alpha_beta_re_im`, `small_alpha_beta_re_im`, optional `kramers_quaternion/`).
   5. `/rdm` (`state_ensemble`, `state_specific_1rdm`, `active_2rdm`, `kramers_1rdm`, `kramers_transition_1rdm`, `kramers_active_2rdm`, and solver provenance subgroups).
   6. `/fields` (static/time-dependent external E/B/A fields, gauge origin, London GIAO flag, time step/frame, `pulse_modes`, `freq_response_1rdm`, `freq_response_2rdm`).
   7. `/multicomponent` (`<Non-BO Quantum Species>`: `coordinate_frame`, `rdm_norm`, `n_species`, `species_<k>` using explicit 1D `lx`, `ly`, `lz`, `coordinates_bohr`, `exponents`).
   8. `/integrals` (`has_integrals`, `basis_space`, `n_basis`, `eri_notation="chemist_pq_rs"`, optional `core_energy_hartree`, `provider`, plus subgroups `one_electron/` for `overlap`, `kinetic`, `nuclear_attraction`, `ecp`, `core_hamiltonian`, `fock`, `multipole_origin_bohr`, `dipole`, `quadrupole`, `linear_momentum`, `angular_momentum`; `two_electron/` supporting `"dense"`, 0-based `"sparse_coo"` (`symmetry_fold` `1` or `8`), `"cholesky_df"`, and optional `gaunt/` & `breit/`; `relativistic/` for `overlap_large`, `overlap_small`, `linear_momentum_ls`, X2C matrices; and `atomic_overlap/` for basin AOMs).
   9. `/aim` (self-contained calculation project container holding `status`, `engine_version`, `wall_time_sec`, `has_topology`, `has_basins`, `has_iqa`, `has_result_v1`, plus subgroups `topology/` for CPs, Hessian eigenvalues & Poincaré–Hopf report; `basins/` for per-atom properties & adaptive error tables; `iqa/` for scalar and 4c DC/DCG/DCB `e_intra`, `e_inter_matrix`, Gaunt/Breit channels & closure reports; optional `contours/`, `arrays/`, and `result_v1/` for embedded `aim.result.v1` manifests).
   10. `/metadata` (`producer`, host package/version, timestamps, checksums).
   11. `/trajectory` (optional multi-frame time-series snapshots).
   12. `/response` (optional linear/magnetic response tensors and relativistic density invariants).
   13. `/wfx_passthrough` (optional UTF-8 raw byte preservation for vendor-specific extension tags).
4. **Magic-Byte Auto-Detection & Lossless Conversion:** Loaders inspect the 8-byte HDF5 signature (`\x89HDF\r\n\x1a\n`); `aim_wfn_load_file` reports `AIM_FMT_H5`, and `aim_wfx_to_h5` / `aim_h5_to_wfx` convert losslessly to IEEE-754 double precision (`max |Δρ| < 1e-13`).
5. **CLI Flag Synonyms, Extension Dictation, & Host `.h5` Non-Collision Guard:** CLI tools accept `--h5`, `--aim_h5` (and `--aim-h5`), and `--aimh5` alongside `--wfx`; when no explicit output path is supplied, the flag dictates the output file extension (`--h5` selects `.h5`, while `--aimh5` and `--aim_h5` select `.aimh5` so AIM HDF5 containers do not collide with native `.h5` files produced by a host quantum-chemistry program). In addition, `aim run` refuses to overwrite any existing non-`aim_h5` `.h5` file and automatically falls back to `<stem>.aimh5` when no explicit HDF5 flag is given and `<stem>.h5` already exists as a foreign host file.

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
3. **Automatic Symmetry-Preserving Γ-Centered k-Point Selector and Geometry Auto Mode (`AIM_KGRID_AUTO = 0`):**
   - Periodic k-point selection and molecular Auto mode are separate paths. `aim_select_kgrid_auto` infers periodic dimensionality from a lattice and atomic coordinates; periodic crystal constructors accept `nk_mp = AIM_KGRID_AUTO` to request their automatic mesh.
     1. **Periodicity Detection (`d ∈ {0, 1, 2, 3}`):** Zero-length lattice vectors are non-periodic. For a cell with atomic coordinates, a vector longer than 18 bohr is also treated as non-periodic when its length minus the atom-coordinate span along that vector exceeds 12 bohr. The remaining active directions define the k-grid dimensionality.
     2. **Point-Group-Preserving Γ-Centered Mesh:** Periodic axes use `N_j = max(1, ceil(R_k |b_j|/(2π)))` with `R_k = 30 bohr` for the insulating mesh; non-orthogonal cells round even counts up to odd Γ-centered values. This selects a mesh; it does not establish that the supplied density has a symmetry.
     3. **BCC Li Metallic Refinement:** The BCC Li built-in model probes the 30-bohr mesh and refines to `R_k = 50 bohr` when its band gap is at or below 0.02 Ha, with Fermi–Dirac smearing at `k_B T = 0.01 Ha`. The rock-salt LiH built-in model uses the 30-bohr mesh.
     4. **Molecular Auto Mode (`d = 0`):** `aim_wfn_from_geometry` accepts nuclear charges, coordinates, net charge, and multiplicity, uses a built-in compact spherical-harmonic Gaussian basis recipe, and runs native McMurchie–Davidson RHF/ROHF. With neutral charge and zero multiplicity, it uses the parity-based default (singlet for an even electron count, doublet for an odd count); it does not compare other spin states or basis sets. It returns `NULL` if no SCF attempt converges, and it does not guarantee the global electronic minimum.
     5. **Built-In Crystal Model from Geometry:** `aim_crystal_model_from_geometry` chooses the BCC Li model when `n_atoms = 1` and the rock-salt LiH model otherwise. It derives the model's cubic lattice constant from the supplied cell volume (`a = cbrt(2V)` for BCC Li, `a = cbrt(4V)` for rock-salt LiH) and requests that model constructor's automatic k mesh. Atomic identities and positions are ignored, as is cell shape beyond its volume. These are built-in test-model densities, not calculations on arbitrary crystals or predictions for lithium or lithium hydride. Zero-volume cells and model constants too small for complete lattice sums are refused without a default replacement; large rock-salt LiH cells also have known basin-population and torus-topology errors.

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
   - The current `aim_dirac_polar_mth` routine returns this electron-sector density and polar bilinears. The horizon selector records metadata; the Compton/Erf kernels are exposed separately and are not consumed by the core basin or IQA integration path. A positive Compton effect and its role in a basin definition remain future, unvalidated work.
3. **Polynomial-Scaling 3-Tier Sector Plugin Contract (`aim_sector_plugin`):**
   - Rather than materializing $2^{2 M_F}$ Fock blades, solvers register in-process (`aim_wfn_from_sector_plugin`) or load dynamically at runtime (`aim_plugin_load_dso` via `dlopen` / `LoadLibraryA` exporting `aim_plugin_init_v1`), streaming compressed $\mathfrak{osp}(2M_F\mid 2M_B) \to 𝒢_{4,4,0}$ moments under three explicitly tagged XC tiers: `AIM_XC_EXACT_2RDM` (exact inactive + active 2-RDM cumulant), `AIM_XC_LOWRANK_MODES` (Cholesky/DF/geminal modes with raw truncation residual reported), and `AIM_XC_KS_DFT` (tagged Kohn–Sham DFT adapter, never conflated with exact 2-RDM `IQA`).
4. **Priority First-Class Registry of Five `G`-Exclusive Subsystem Observables (Inaccessible to Classical $3\times 3$ Dyadics):**
   - Because $\mathbb{R}^3 \otimes \mathbb{R}^3 \cong \mathbf{1}^+ \oplus \mathbf{3}^+ \oplus \mathbf{5}^+$ under $O(3)$ is strictly parity-even, single-valued under $\mathrm{SO}(3)$, origin-fixed, and purely spatial, `AIM` prioritizes five native $𝒢_{4+M_F,4+M_F,0\mid M_B,M_B}$ subsystem observables to which classical $3\times 3$ dyadics are structurally blind:
     1. **Signed Electromagnetic Pontryagin Chirality (`Grade 4` of $F^2/(8\pi)$):** $\Pi_{\mathrm{EM}}(\Omega_A) = \frac{1}{4\pi}\int_{\Omega_A} (\mathbf{E}\cdot c\mathbf{B}_{\mathrm{au}})\,d^3r$, separating $(R)$ vs $(S)$ parity enantiomers (`3x3` Maxwell stress dyadic difference $= 0$).
     2. **Relativistic MTH Pseudoscalar & Klein Angle (`Grade 4` of $\psi\tilde{\psi}$):** $\Omega_{\mathrm{ps}}(\Omega_A) = \int_{\Omega_A} \omega\,d^3r$ and $\beta(\mathbf{r}) = \operatorname{atan2}(\omega, \sigma)$ (`aim_dirac_polar_mth`), separating opposite relativistic spinor helicities and atomic parity violation (`3x3` spatial Hessian difference $= 0$).
     3. **Double-Cover $\mathrm{Spin}^+(1,3)$ Holonomy Sign (`Even Spinor Rotor` $R$):** Loop holonomy $h(\mathcal{C}) = \operatorname{sgn}\langle R(2\pi)\widetilde{R}(0)\rangle_0 \in \{+1, -1\}$ around conical intersections, Kramers pairs, and half-quantum Aharonov–Bohm rings (`SO(3)` dyadic difference $= 0$).
     4. **Origin-Invariant Conformal Ion Multipole Bundle (`Grade 1` of $𝒢_{1,4,0} \subset 𝒢_{4,4,0}$, spatial vectors of square $-1$ as in the West-Coast signature, with $e_+^2 = +1$ and $e_-^2 = -1$; the Euclidean conformal algebra with spatial squares $+1$ is $𝒢_{4,1,0}$):** $D_A = \mathbf{d}_{\mathrm{raw}}(\Omega_A) + Q(\Omega_A) e_o$ (`aim_covariant_dipole44`), preserving $D_A^2 = -|\mathbf{d}_{\mathrm{raw}}(\Omega_A)|^2$ under arbitrary origin shifts on net-charged basins.
     5. **Fermion–Boson $\mathfrak{osp}(2M_F\mid 2M_B)$ Vibronic & Polaritonic Basin Cumulants:** Non-adiabatic nuclear recoil and cavity-photon Weyl moments (`fetch_weyl_moments` in `aim_sector_plugin`) distinguishing vibronically entangled states that share an identical electronic 1-RDM.
5. **Zero-ODE Variational Surface Solver (`v1.4.0`):**
   - Steepest-ascent trajectories $\dot{\mathbf{r}} = \nabla\rho(\mathbf{r})$ are characteristics of the linear first-order PDE $\nabla\rho\cdot\nabla\Theta_A = 0$. `AIM` provides one **zero-ODE** public solver, for an interatomic surface patch, alongside ray-bisection quadrature:
     1. **Bounded-Ball 2D Chebyshev–Fourier IAS Collocation + Gauss–Maxwell Boys Surface Flux (`aim_ias_gauss_maxwell_zero_ode` / `aimIASGaussMaxwellZeroODE`):** Solves the algebraic zero-flux residual $\frac{\nabla\rho\cdot\mathbf{n}_{\mathrm{out}}}{|\nabla\rho|\,|\mathbf{n}_{\mathrm{out}}|}\,\rho^{0.15} = 0$ on $\mathcal{S}_{A\mid B} \cap B_{R_{\mathrm{ball}}}(\mathbf{R}_A)$ via analytical-Hessian damped Gauss–Newton collocation (the `0`-iteration short-circuit to the circular mirror disk of a molecular $\mathrm{Pin}(4,4)$ reflection exchanging $A \leftrightarrow B$ is off in 1.7.1), closes $\partial(\Omega_A \cap B_{R_{\mathrm{ball}}})$ with the analytical spherical cap on $S_{R_{\mathrm{ball}}}(\mathbf{R}_A)$ to cancel all $1/r^{\ell+2}$ multipole tails identically, and obtains $Q(\Omega_A) = \frac{1}{4\pi}\oint \mathbf{E}_{\mathrm{tot}}\cdot\mathbf{n}_{\mathrm{out}}\,d\mathcal{S}$ with **zero ODEs and zero 3D volume grid points**. A pair whose bond path does not join $A$ and $B$ (a density maximum between the nuclei, as the non-nuclear one midway in Li$_2$, or a third atom on the segment) has no single surface $\mathcal{S}_{A\mid B}$ and is refused with `AIM_ERR_UNSUPPORTED` (since 1.7.1): the bond path of the saddle found must end at both atoms, and two minima of the density at the 25 sample points of the segment refuse the pair before a saddle is chosen. Where the search for a bond saddle runs and finds none, as for the para carbons of benzene, the status is `AIM_ERR_CONVERGE` (-6) instead (1.7.0 answered those from the ring point).
     2. **No trajectory-free basin integrator is provided.** `aim_integrate_basins_zero_ode` / `aimIntegrateBasinsZeroODE` keep their historical names for compatibility, **are not zero-ODE**, and return the results of `aim_integrate_basins`. That integrator takes **every** segment of every ray from a nucleus whose points ascend to it (probes every 0.3 bohr to 8 bohr, then in ratios of 1.3, shortened near any nucleus more than 6 bohr from the origin of the rays, out to $10^4$ bohr with IQA; without IQA a ray ends, never running to infinity, once it is 4 bohr beyond every nucleus and the density is negligible; an ascent that ends on a maximum of density $10^{-8}$ or more (Gaussian tail maxima included) missing from the attractor list leaves the basin report unconverged, and its starting point goes to the listed attractor nearest to that point, so that such a basin is shared among the listed attractors by distance on every call path (since 1.7.1; 1.7.0 took the attractor nearest to the maximum, which rounding decides when it lies midway between two, as in Li$_2$)), follows $\nabla\ln\rho$ so that ownership stays defined where $\rho$ underflows, maps the unbounded segment so that the $r^{-4}$ field-energy tail is integrated, places each crossing with an ascent error of $3\times10^{-7}$ bohr per step, at both ends of its bracket since 1.7.1 (1.7.0 kept the owners of its coarser samples there; a looser ascent biased $L(\Omega)$ by $10^{-5}$ hartree on every grid) unless the ray's list of 2048 points fills first, which takes on the order of a hundred changes of owner along one ray (the basin report then counts the ray as unconverged), and integrates over directions $(\theta,\phi)$ about a pole towards a neighbouring atom. Between probes it finds the thin sheets of the basin that separate two other basins, by bisecting every change of owner, and the shallow gaps, by following minima along the ray of the smallest $|\nabla\ln\rho|$ met on the ascent (it vanishes on an interatomic surface). Where a ray grazes a surface the ray integral has a square-root onset along a curve of directions, so each meridian is split at the polar angles where the set of surfaces met changes, with a quadratic change of variable towards them, and refined with Gauss–Kronrod 7/15 panels; the meridians are integrated over $\phi$ adaptively with the same rule. The partition and both rules see the density only through callbacks (`aim_basin_field`) and a list of attractors, which `aim_integrate_attractor_basin` (`aimIntegrateAttractorBasin`) lets the caller supply, non-nuclear ones included. `aim_integrate_density_basins` (C17 and the Wolfram FFI) takes that list from the sampled critical-point search and so gives a non-nuclear maximum its own basin; it refuses a list in which a nucleus has no maximum or several within 0.3 bohr, reports a Poincaré–Hopf mismatch, carries no completeness guarantee and computes no IQA. The other entry points still assume one attractor per nucleus. The C17 and Wolfram FFI `aim_integrate_density_basins` default now uses Biegler–König natural-flow coordinates and may retry with a flagged legacy ray fallback; it has no IQA or completeness guarantee. The pointer-free native Wolfram reference retains the legacy ray and angular rules (`aimIntegrateAttractorBasin`) and intentionally does not mirror the C default, so algorithm-parity comparisons use the explicit C `_ray` entry point. It has no native mirror of the critical-point search and hence none of `aim_integrate_density_basins`. The atomic IQA energies therefore cover space exactly once. `aim_integrate_atom_adaptive` takes tolerances and a ray budget and reports achieved radial and angular error estimates; they are differences of embedded rules, not bounds, and a segment or gap that neither search shows can be missed. A listed attractor is checked to be a maximum, and each capture ball is also sampled along the principal axes of the maximum, so that a small basin between saddles close to its maximum is much less often swallowed and reported converged (the checks are sampled, not a proof; the model cases are in `tests/test_basin_exact.c`). An ascent that the unit-speed rule cannot finish, beside a nearly degenerate pair of critical points, is carried on by exponential steps of the linearized gradient field. Where two nuclei or two listed attractors are closer than 1 bohr, the lengths built into the integrator are taken in units of that distance. `converged` also requires the summed radial estimates to meet the tolerances and the integral of $K - G$ to lie within 20 times the tolerance of its radial rule (since 1.11.0). Per-atom IQA energies converge much more slowly than populations (the far field is shared by solid angle). The surface solver of item 1 treats one pairwise surface inside a ball; it is not a general whole-basin solver.
6. **Multicomponent densities, reduced density matrices, and the proposed horizon notation:**
   - Use the [evolving natural atom and natural IAS](MULTICOMPONENT_HANDOFF.md#the-evolving-natural-atom-and-natural-interatomic-surface) as the subsystem geometry. Carry one shared time through the physical-space, pair, and triple views. Record caps, side motion, relative flux, and sources. Classify spacetime critical events with the full time–space Hessian, including its mixed blocks.
   - The nonrelativistic MC-AIM field is $\Gamma_{\mathrm{MC}}(\mathbf{r}) = \sum_s (m_e/m_s)\,\rho_s^{(1)}(\mathbf{r})$, where each $\rho_s^{(1)}$ is a species number-density marginal from the same many-particle state and common body-frame coordinate. It is nonnegative, not guaranteed strictly positive. Its 3D zero-flux basins are defined from $\nabla\Gamma_{\mathrm{MC}}\cdot\mathbf{n}=0$. The current `aim_wfn` topology and basin APIs remain electron-density APIs; the optional provider callback is not wired into those solvers.
   - Keep the relativistic electron-sector field $\Gamma_e=J_e^0=\psi_e^\dagger\psi_e\ge0$ separate from $\Gamma_{\mathrm{MC}}$. The current Dirac polar routine returns $\Gamma_e$, not the all-particle MC-AIM field.
   - Use species- and order-labeled reduced densities: $\gamma_s^{(1)}$, $\Gamma_{st}^{(2)}$, $\Gamma_{epp}^{(3)}$ for full non-Born–Oppenheimer H$_2^+$, and $\Gamma_{eHD}^{(3)}$ for full non-Born–Oppenheimer HD$^+$. The diagonal of each full three-body density is the joint coordinate probability; contractions give the lower-order marginals. In ordered particle-counting normalization, the H$_2^+$ $epp$ trace is $N_eN_p(N_p-1)=2$, while the unit-normalized joint probability integrates to 1; state the convention explicitly. The HD$^+$ $eHD$ trace is $N_eN_HN_D=1$. $\Gamma_{\mathrm{MC}}$ is built from one-body marginals, while pair and three-body densities describe correlations. Do not conflate 3D $\Gamma_{\mathrm{MC}}$ topology with topology of a joint configuration-space density.
   - A full non-Born–Oppenheimer three-particle state may be represented after center-of-mass and rotational reduction by the three interparticle distances, with the appropriate internal-coordinate measure and triangle domain. H$_2^+$ additionally has proton-exchange symmetry under interchange of the two electron–proton distances; HD$^+$ does not have H–D exchange symmetry. Any low-rank, natural-function, or other numerical “factor” decomposition of a 3-RDM must state its convention and must not be treated as a unique physical topology by itself. A fixed-R mass-only model has no quantum nuclear coordinates and therefore no proton RDM; report its electronic-density and basin changes separately from this later three-body rung.
   - For H$_2^+$, proton exchange statistics couples spatial exchange symmetry to nuclear spin and rotational state; for HD$^+$, H and D are distinguishable. A labeled equal-mass control has the same symmetric spatial ground state under the spin-free Coulomb Hamiltonian, so it is a useful null control, not a new density term. An exchange-odd sector is a distinct state and must be labeled with its spin/rotational assumptions.
   - The indexed $\Gamma_{i,j}(\mathbf{r})$ / $\Gamma_i^\mu(x)$ polymomentum matrix and positive Compton-horizon construction remain proposed notation/models, not implemented zero-flux contracts. Their definitions and claims require independent derivation before entering the ABI or site conclusions. Orbital/spinor RDM matrix elements are written $\rho_{pq}(\mathbf{r})$ and remain distinct from spatial species marginals.

7. **Adaptive RK23 Curved-IAS Stepper & 15-Rung `ℒ_chem` Summit Model (`v1.5.0`):**
   - The radial rule of `aim_integrate_basins` / `aimIntegrateBasins` is composite adaptive Gauss–Kronrod 7/15 on each ray (`n_rad` is validated but unused by it); in C, `aim_integrate_basins_tol` sets the tolerances and returns radial error estimates.
   - Star-domain ray-bisection (`aim_integrate_basins` / `aimIntegrateBasins`) seeds $(3,-3)$ attractors (`aim_find_basin_attractors`; their mirror symmetrisation is off in 1.7.1) and traces ascent characteristics via an embedded 3rd-order Bogacki–Shampine RK23 (`FSAL`) controller with $\mathrm{Pin}(4,4)$ mirror-plane stage guards (off in 1.7.1: no planes are recorded) and scale-proportional vacuum tail acceleration.
   - `aim_h2p_lchem_max` (`aimH2pLChemMax` / `aimCH2pLChemMax`) evaluates a finite variational Laguerre–Legendre prolate-spheroidal ETO model for $\mathrm{H}_2^+$ and $\mathrm{HD}^+$. Its `E_QED_tot` is only the fixed-nucleus electronic leading $\mathcal{O}(\alpha^3)$ Bethe-log radiative contact term, using piecewise-linear interpolation of Korobov, Hilico, and Karr's published nonrelativistic Bethe logarithm table over $0 \le R \le 7$ bohr. QED-enabled calls outside that range are rejected. Nuclear-recoil $\mathcal{O}(\alpha^3)$ terms and higher radiative orders are omitted; this output is not a complete molecular QED correction. The other flags expose model terms and do not imply independent validation. With `rung_flags = 0`, the result recovers the clamped $\mathcal{L}_{\mathrm{BO}}$ baseline (`Principle 7`).

8. **Foundations: the three axioms and the First Principles page (the register entries K1 to K3 were approved by the maintainer on 2026-12-12, register version 1.6; the page itself is in review):**
   - [`site/first-principles/source.txt`](site/first-principles/source.txt), built to the page `first-principles` of the site, is the project's statement of its foundations and the source that the register, this document, the other pages and the code cite for them. Where one of them disagrees with it, the disagreement is a defect to be resolved by a recorded revision. Revise it by the rules of its section 13: edit the source, never the HTML; claim identifiers `FP-nn` are permanent; a status rises only with evidence the builder can check (`tools/build_first_principles.py`, and `--check` in review); every change to an axiom is a row of its revision history.
   - **K1 (the law).** The stationary action of $\mathcal{L}_{\mathrm{chem}}$, gauge covariant, on flat spacetime of signature $(+,-,-,-)$; in space, on a named slice, its Pauli–Schrödinger reduction. **K2 (subsystems).** A subsystem is a region of a named slice, its observables are regional integrals of local densities of the slice, and the kinetic energy of every region is nonnegative. **K3 (atoms).** A region is closed when the first variation of its regional action under every local real rescaling of the amplitude, $\delta\psi=\varepsilon\psi$, has no boundary term other than one that is identically zero; an atom is an open closed region whose closure contains exactly one attractor of the positive density $\rho_u=\psi^\dagger\psi$ of the slice. The phase channel is not asked to close: its boundary term is the allowed current.
   - **Consequences that code may rely on, each with its status on the page:** the representative of the kinetic density is $G=\tfrac{\hbar^2}{2m}(D\psi)^\dagger\!\cdot D\psi$, not the Laplacian form $K$ (FP-06, Lean); the atomic boundary condition is $\nabla\rho\cdot\mathbf{n}=0$ and no multiple, constant or monotone function of $\rho$ changes it (FP-10, FP-12); a closed region with one attractor is the basin of that attractor up to a set of measure zero (FP-18); the critical points obey $n-b+r-c=1$ (FP-23).
   - **Notation fixed by the page.** $J^0$ always means $\psi^\dagger\psi$ (never $-\tfrac{\hbar^2}{4m}\nabla\rho$); that vector is the *dilation flux* $\mathbf{F}=-\tfrac{\hbar^2}{4m}\nabla\rho$. $\rho_u=u_\mu J^\mu/c$ is the density of a named slice $u$; $\rho_S=\bar\psi\psi$ (indefinite) and $\rho_{\mathrm{prop}}=\tfrac1c\sqrt{J\cdot J}$ are distinct fields and are not interchanged with $\rho_u$. $K-G=-\tfrac{\hbar^2}{4m}\Delta\rho$. A statement is tagged proved in Lean, checked exactly, argued, recalled or open, and no claim in code comments, documentation or the site may be stronger than its tag.
   - **Selector tiers.** A field proposed as the selector of the atoms is scored by the five marks of the page (section 9) and counted by the marks it meets: all five is **Green**, four is **Yellow**, three or fewer is **Red**. Green is admissible. Yellow is provisional: code may use it only with the failed mark reported on every result. Red is a diagnostic and is never presented as an atom definition. A mark counts when it is shown to hold or does not apply to the field; a failed or open mark does not count; the registry also records the best-case tier if every open mark were shown (`site/first-principles/selectors.json`, recomputed by `tools/build_first_principles.py`). The registry is in the C ABI: `aim_selector_count`, `aim_selector_get`, `aim_selector_find`, `aim_selector_tier_of_marks` (`src/aim_selector.c`, generated by `tools/gen_selector_registry.py`). The marks: M1 its boundary term is the one a deformation class of K3 produces; M2 the regional kinetic and virial energies close without anomaly; M3 it is nonnegative; M4 its basins partition space and are fixed by their peaks; M5 charge may cross its boundary. Code that offers a selector declares its field, its slice, its marks and its tier, and never presents the open competitor $\rho_{\mathrm{prop}}$ (Red now, Green in the best case) as established (FP-25). At present the Green selectors are the nonrelativistic density $\rho$, $J^0$ in space ($\rho_u=J^0$ on a named slice, $\Gamma_e$ at the nuclear rest frame) and the monotone functions of them (the same atoms); $J^0$ in spacetime (the worldtubes of the slice basins) is Yellow, because the closure of a moving atom with a dynamical field is open (First Principles, section 10.8, FP-43).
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
    "patch": 1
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
      "C17",
      "WolframLanguage15",
      "WolframLanguage15CallingC"
    ],
    "c_standard": "c17",
    "forbid_vla": true,
    "forbid_c_complex": true,
    "forbid_c_threads_h": true,
    "forbid_mutable_globals": true,
    "amalgamation_relpath_h": "amalgamation/aim.h",
    "amalgamation_relpath_c": "amalgamation/aim.c",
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
    "max_angular_momentum": 6,
    "keith_wfx_max_type_id": 84,
    "keith_reverse_lex_switch_l": 5,
    "spherical_shell_sizes": [1, 3, 5, 7, 9, 11, 13],
    "cartesian_shell_sizes": [1, 3, 6, 10, 15, 21, 28],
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
    "iqa_canonical_name": "IQA",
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
    ]
  }
}
```
<!-- AIM_CONVENTIONS_JSON_END -->
