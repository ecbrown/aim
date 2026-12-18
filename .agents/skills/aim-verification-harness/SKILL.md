---
name: aim-verification-harness
description: Verify pure-C17 libaim builds, modular and hosted CTest suites, Linux + BSD VM builds, physical basin/BIE closure tolerances, and aim CLI/serve/mcp outputs before committing changes.
---

# AIM Verification Harness

## 1. Standard Build & CTest Gates

Use `build-dev/` for local verification while QC campaigns depend on the production executable:

```bash
cmake --build build-dev -j 8
ctest --test-dir build-dev -R "c_conventions|c_h5|c_ao_jets|c_density_jet|c_cli_modes" --output-on-failure
```

Verify each public API against both library forms: against `libaim` (`*_c`) and against the single-file hosted distribution with detected system BLAS/LAPACK (`*_hosted_c`, labeled `hosted`). The `aim_hosted_internal` fallback is also compiled and exercised by `c_linalg_hosted_internal`.

When modifying portable system headers or CLI/socket/terminal code, verify all four `100G` BSD KVM VMs (`4` vCPUs, `8 GiB` RAM each):

```bash
cmake --build build-dev --target aim_freebsd aim_openbsd aim_netbsd aim_dragonflybsd
```

## 2. Physical Closure, Integrity, & Refusal Checks

Verify CLI, container, and QC-host deliverables using `build-dev/bin/aim verify --audit <file.aimh5|wfx|json>`:

- **Poincare-Hopf Euler check:** Non-degenerate finite molecules satisfy $n - b + r - c = \chi$ (`1` on connected $\rho \ge \rho_{\text{floor}}$ regions). Inspect `AIM_CPS_SEPARATE_REGIONS` and `AIM_CPS_DEGENERATE_POINTS` flags when $\chi \ne 1$.
- **Unforced integrated closure:** Verify $|\sum_A N(\Omega_A) - N_{\text{elec}}| \le \max(5\times 10^{-3}, 2\times 10^{-4} N_{\text{elec}})$ and $|\sum_A L(\Omega_A)|$ near zero. Post-hoc residual rescaling is forbidden.
- **Valid `BIE`, Walled-Off `Keith–Bader` / `Oviedo` Baselines, & Closure:** Check $K(\Omega_A) - G(\Omega_A) = L(\Omega_A)$ and $\sum_A E_{\text{BIE}}(A) \approx E_{\text{tot}}$ when pair density is determined (`AIM_ERR_UNSUPPORTED` otherwise). Core `aim` APIs refuse ill-posed response/virial constructs; literature comparisons (`Keith–Bader` Stark/GIAO/MC-QTAIM and `Oviedo` IQA) run strictly through `include/aim/legacy.h` (`c_legacy_wall`, `c_legacy_wall_hosted`) and must prove reconciliation by exact sum closure.

## 3. Multicomponent, Relativistic, & Spacetime Reporting Gate

Every multicomponent (`MC-AIM` / `NEO-FCI` / joint 3-body ETO) and relativistic benchmark (`c_fci_stark`, `aim fci {h2+,hd+} --series`, manual tables) must report and verify all four objects explicitly:

1. **3D Space vs. 4D Spacetime Critical Points:** Report instantaneous 3D spatial CPs (`(n, b, r, c)`) alongside 4D spacetime Hessian CPs (`rank4 = 3` stationary eigenstate worldline ridge vs. `rank4 = 4, sig4 = -2` coherent/driven 4D event).
2. **Joint-Manifold Searches & Integrations:** State and compute CPs and zero-flux basin integrals in the joint nuclear–electronic manifold (e.g., collinear joint saddle $(R^*, z_{e,\text{rel}}^*)$ with `(4, -2)` normal Hessian and mass-conormal $\sum_A N_A^{\text{joint}} = 1$).
3. **Classical Comparator Line $\mathcal{C}_{\text{cl}}(R_{\text{cl}})$:** Evaluate conditional slice populations and BCP shift along clamped classical nuclear coordinates for direct comparison against classical BO nuclei.
4. **Four-rung energy and expectation-value checks.** State the operator, coordinate frame and measure for every reported expectation (joint nuclear–electronic state, conditional electronic state at the classical geometry, one-body marginal, or worldtube). A distributed separation must satisfy ⟨1/R⟩ > 1/⟨R⟩. Compare clamped charge-symmetric electronic energies and responses at the stated R against clamped references, and the nonrelativistic joint ground energy, mean separation and J=0 vibrational interval against independent three-body values. Identify the projected channels and relativistic terms used on each rung. Report the error of every total energy against the same threshold-derived spectroscopic reference in CONVENTIONS.md. At R=2 bohr the clamped Dirac correction lowers an energy already below the finite-mass ground state, increasing the absolute error on the first step. Preserve this measured increase in the series. Check the nonrelativistic limit at fixed basis, masses and geometry to within 10⁻⁸ Ha, and compare the external QC calculations using their matched Hamiltonians and bases.

## 4. Known Build/Performance Pitfalls & Multi-Host `RelWithDebInfo` Matrix

- **`c_conventions` Alphabetical `AIM_QC_*` Check:** Exclude non-program control options (`AIM_QC_ALL`, `AIM_QC_STAGE_ONLY`) when verifying strict ASCII ordering of the 59 `option(AIM_QC_<PROG> ...)` toggles in `tests/test_conventions.c`.
- **4c Wood–Boring Fixed-Point Update (`aim_fci_eto.c`):** Because `S` assembles the full effective Hamiltonian $H_{\text{eff}}(E_{\text{cur}}) = T_{\text{KB}}(E_{\text{cur}}) + V$, the fixed-point update is `E_next = ev_h[sel_idx]` directly (never `E_cur + ev_h[sel_idx]`).
- **Coupled-Channel Radial DVR NMR Gating (`aim_fci_eto.c` & `aim_fci.c`):** Keep `compute_nmr = 0` (`aim_eto_run_dm_internal`) and axial `m_max = 0` across radial DVR energy/Stark knots and static series Stark probes; evaluate $m_{\max}=1$ Biot–Savart NMR only at zero-field / the 3-knot core Gauss probe (`>25x` speedup).
- **Hosted Single-File Warnings:** Mark file-static helpers in `hosted/aim.c` that may be unused in subset TU builds so strict `-Wall -Wextra -Werror` remote Clang builds stay clean.
- **Sanitizer & 6-Host `RelWithDebInfo` Gate (Over Tailscale + Local KVM):**
  - Run ASan (`build-asan`, removed before commit) and `/usr/bin/valgrind --error-exitcode=1` on new solver CTests.
  - Build and test all remote experiments under `-DCMAKE_BUILD_TYPE=RelWithDebInfo` (`prefer clang`, Apple Clang default on macOS for `aim`; `mini` is out of service):
    - `mac` (Tailscale): `-j 8`
    - `nuc` (Tailscale WSL2 `Ubuntu-24.04` + Valgrind): `-j 4`
    - 4 BSD KVM VMs (`aim_freebsd`, `aim_openbsd`, `aim_netbsd`, `aim_dragonflybsd`, `4` vCPUs / `8 GiB` RAM / `100G` disk): `-j 1` for heavy QC builds.

## 5. Debugging Slow or Unconverged Basin Runs

- Keep `max_angular_patches=512` for non-NNA runs with BIE enabled and `1024` for NNA-rich / non-BIE runs when setting the C integration options. For a saved calculation use `aim refine <file.aimh5> --finer` or choose an explicit `--scale S`.
- Only activate the multipole density guide at large primitive/AO counts (`nao >= 256` or `n_prims >= 256` for 4c).
- Inspect the saved basin table before selective refinement. The CLI takes one-based basin numbers, for example `aim refine <file.aimh5> --basins 1,2 --finer`. Use `--coarser` to reduce resolution.
