---
name: aim-verification-harness
description: Verify pure-C17 libaim builds, modular and hosted CTest suites, Linux + BSD VM builds, physical basin/IQA closure tolerances, and aim CLI/serve/mcp outputs before committing changes.
---

# AIM Verification Harness

## 1. Standard Build & CTest Gates

Always run out-of-source builds in `build/` with `-j 8` when host campaigns are active:

```bash
cmake --build build -j 8
ctest --test-dir build -R "c_conventions|c_h5|c_ao_jets|c_density_jet|c_cli_modes" --output-on-failure
```

Every C public-API test runs twice: against `libaim` (`*_c`) and against the single-file hosted distribution (`*_hosted_internal_c`, labeled `hosted`). Both must pass.

When modifying portable system headers or CLI/socket/terminal code, verify all four `100G` BSD KVM VMs (`4` vCPUs, `8 GiB` RAM each):

```bash
cmake --build build --target aim_freebsd aim_openbsd aim_netbsd aim_dragonflybsd
```

## 2. Physical Closure, Integrity, & Refusal Checks

Verify CLI, container, and QC-host deliverables using `build/bin/aim verify --audit <file.aimh5|wfx|json>`:

- **Poincare-Hopf Euler check:** Non-degenerate finite molecules satisfy $n - b + r - c = \chi$ (`1` on connected $\rho \ge \rho_{\text{floor}}$ regions). Inspect `AIM_CPS_SEPARATE_REGIONS` and `AIM_CPS_DEGENERATE_POINTS` flags when $\chi \ne 1$.
- **Unforced integrated closure:** Verify $|\sum_A N(\Omega_A) - N_{\text{elec}}| \le \max(5\times 10^{-3}, 2\times 10^{-4} N_{\text{elec}})$ and $|\sum_A L(\Omega_A)|$ near zero. Post-hoc residual rescaling is forbidden.
- **Valid `IQA` & Refused Constructs:** Check $G(\Omega_A) - K(\Omega_A) = L(\Omega_A)$ and $\sum_A E_{\text{IQA}}(A) \approx E_{\text{tot}}$ only when pair density is determined (`AIM_ERR_UNSUPPORTED` otherwise). Legacy ill-posed atomic response partitioning is always refused.

## 3. Debugging Slow or Unconverged Runs

- Keep `max_angular_patches=512` for non-NNA runs with IQA enabled and `1024` for NNA-rich / non-IQA runs unless explicitly refining via `aim refine --max-patches N`.
- Only activate the multipole density guide at large primitive/AO counts (`nao >= 256` or `n_prims >= 256` for 4c).
- Use `aim graph` first to inspect `basin_id` indices (`0..N_attr-1`), then iterate fast on single troublesome basins using `aim refine <file.aimh5> --basins <id> --max-patches 2048`.