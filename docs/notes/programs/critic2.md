# Literature & Software Comparator Note: `critic2`

- **Role:** Periodic & Molecular Topology Comparison Reference (Victor Otero-de-la-Roza et al.)
- **Comparison with `aim`:** Supports periodic promolecular/Bader comparisons and `.cube` cross-checks; `aim` replaces heuristic grid-only boundaries with exact Biegler-König natural flow and persistent-homology superbasins.
- **Boundary Policy:** Literature comparators and legacy response partitioners are isolated behind `AIM_ALLOW_LEGACY_COMPARISON=1` (`aim/legacy_comparison.h`).
