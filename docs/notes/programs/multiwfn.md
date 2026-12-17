# Literature & Software Comparator Note: `multiwfn`

- **Role:** Wavefunction & Real-Space Descriptor Comparison Reference (Tian Lu)
- **Comparison with `aim`:** Interactive orbital/ELF/LOL/RDG/AIM comparator; `aim` provides strict C17 6-jet error bounds (`aim_eval_density_jet`), punctured-Maxwell IQA, and four-component Dirac `J^0` selectors.
- **Boundary Policy:** Literature comparators and legacy response partitioners are isolated behind `AIM_ALLOW_LEGACY_COMPARISON=1` (`aim/legacy_comparison.h`).
