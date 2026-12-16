# Literature & Software Comparator Note: `topond`

- **Role:** Periodic CRYSTAL / Solids AIM Comparator (Carlo Gatti & Stefano Casassa)
- **Comparison with `aim`:** Historical periodic topological reference for crystal densities; `aim` integrates periodic FFT/reciprocal-lattice fields under `/periodic` in `.aimh5` and `Qbox`/`QE`/`Elk` hosts.
- **Boundary Policy:** Literature comparators and legacy response partitioners are isolated behind `AIM_ALLOW_LEGACY_COMPARISON=1` (`aim/legacy_comparison.h`).
