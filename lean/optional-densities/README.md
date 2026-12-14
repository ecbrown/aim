# Optional certificates: H3+ and LiH

Sources of the H3+ and LiH certificate trees of the real-densities stream, with import names flattened. They are not
part of the default build or of `Check.lean`: no annotation, hash or approval state. Proposed, unreviewed.

```sh
sh optional-densities/build.sh /path/to/a/new/scratch/directory     # from lean/
```

Measured by the stream with one Lean thread on a loaded 22-thread machine: H3+ 19 tree pieces 858 s and final module
91 s; LiH 8 pieces 312 s and final module 57 s; a single piece file about 4 GB resident. The kernel replay repeats the
work. The data modules are generated from PySCF 2.15.0 RHF/STO-3G calculations (rounded rational models; the exact
molecules are not certified); the trees come from untrusted generators and are checked by the Lean kernel
(`decide +kernel`).

- H3+: `H3.topology`, `H3.census` (complete critical points on all of space, basin partition, Poincare-Hopf).
- LiH: `LiH.three_critical_points`, `LiH.complete_in_cylinder`, `LiH.inwardAtInfinity`, `LiH.rho_ae_pos`,
  `LiH.rho_tendsto_zero`. Completeness holds only in the cylinder of radius 2 between z = -2 and z = 5.
