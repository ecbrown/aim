---
name: aim-verification-harness
description: Verify libaim builds, CTest suites (quick/slow/amalgamated/wolfram), physical basin/IQA closure tolerances, and aim CLI outputs. Use before committing changes or when diagnosing topological or integration failures.
---

# AIM Verification Harness

## 1. Standard Build & CTest Gates

Always run out-of-source builds in `build/` with `-j 8` when host campaigns may be active:

```bash
cmake --build build -j 8
ctest --test-dir build -R "c_conventions|c_h5|c_ao_jets|c_density_jet" --output-on-failure
```

Every C public-API test runs twice: against `libaim` (`*_c`) and against the single-file amalgamation (`*_amalg_internal_c`). Both must pass.

For Wolfram Language 15 verification, always obey the 4-seat `WolframKernel` limit using `wolfram/run_seat_guarded_wolfram.sh` or `ctest --test-dir build -L wolfram`.

## 2. Physical Closure & Audit Checks

Verify CLI and QC-host deliverables using `build/bin/aim verify <file.aimh5>` and `tools/aim_output_audit.py`:

- **Poincare-Hopf Euler check:** Non-degenerate finite molecules satisfy $n - b + r - c = \chi$ (`1` on connected $\rho \ge \rho_{\text{floor}}$ regions). Inspect `AIM_CPS_SEPARATE_REGIONS` and `AIM_CPS_DEGENERATE_POINTS` flags when $\chi \ne 1$.
- **Integrated charge closure:** Verify $|\sum_A N(\Omega_A) - N_{\text{elec}}| \le \max(5\times 10^{-3}, 2\times 10^{-4} N_{\text{elec}})$ and $|\sum_A L(\Omega_A)|$ near zero (`~1e-6` or smaller cleanly integrated). Near-pitchfork thin non-nuclear attractors (`NNAs`) require exact `NNA` basins plus aligned population closure.
- **Kinetic & IQA identity:** Check $G(\Omega_A) - K(\Omega_A) = L(\Omega_A)$ and $\sum_A E_{\text{intra}}(A) + \tfrac{1}{2}\sum_{A\ne B} V_{\text{inter}}(A,B) \approx E_{\text{tot}}$ whenever active/inactive 2-RDMs are available.

## 3. Debugging Slow or Unconverged Runs

- Keep `max_angular_patches=512` for non-NNA runs with IQA enabled and `1024` for NNA-rich / non-IQA runs unless explicitly refining via `aim refine --max-patches N`.
- Only activate the multipole density guide at large primitive/AO counts (`nao >= 256` or `n_prims >= 256` for 4c).
- Use `aim graph` first to inspect `basin_id` indices (`0..N_attr-1`), then iterate fast on single troublesome basins using `aim refine <file.aimh5> --basins <id> --max-patches 2048`.
