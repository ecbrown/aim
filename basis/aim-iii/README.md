<!-- (C) 2026 Eric C. Brown -->

# AIM-III: hydrogen to neon, sulfur, chlorine, bromine and krypton

A Gaussian basis set made for the electron density: the place of the atomic surfaces, the maxima at the nuclei, the spin density, and the response to an electric field. All electrons, uncontracted, spherical functions. Version 1, frozen on 28 December 2026.

| File | Format |
|---|---|
| `aim-iii.nw` | NWChem; PySCF reads it too |
| `aim-iii.gbs` | Gaussian |

| H | He | Li | Be | B | C | N | O | F | Ne | S | Cl | Br | Kr |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 34 | 34 | 60 | 69 | 76 | 81 | 81 | 81 | 81 | 76 | 92 | 92 | 152 | 152 |

The numbers are functions per atom.

```python
from pyscf import gto, scf
basis = {e: gto.basis.load('basis/aim-iii/aim-iii.nw', e) for e in ('H', 'F')}
mol = gto.M(atom='F 0 0 0; H 0 0 1.7328', unit='Bohr', basis=basis)
scf.RHF(mol).run()    # -100.0703098
```

The test of the set, with its limits and results, is in the manual, section "The basis set AIM-III".

## Origin and license

AIM-III is adapted from the Dyall v3z and v4z basis sets: Kenneth G. Dyall, "Dyall dz, tz, and qz basis sets for relativistic electronic structure calculations", Zenodo (2023), https://doi.org/10.5281/zenodo.7574629, licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The exponents were taken from the copy in PySCF 2.15.1. Kenneth G. Dyall has not reviewed or endorsed this set.

What was changed:

- the outer s and p exponents were replaced by evenly spaced ones, optimized for the Hartree–Fock energy of small molecules without and with an electric field;
- the softest s and p exponents are never tighter than those of Dyall v3z; on S, Cl, Br and Kr they are those of Dyall v4z, which reach further out;
- sharp s functions were added, each 4 times the last, until the exponent passed 5000 Z² (none was needed on S, Cl, Br and Kr), and one sharp p function from lithium on;
- the polarization functions are those of Dyall v4z up to the highest angular momentum of v3z, with one softer function in the first of them, two on C, N, O and F, and none on Li and Be, where the functions of v4z that serve core correlation were left out;
- on Br and Kr the outer three d exponents are those of Dyall v4z, with one softer; the inner d exponents are those of v3z.

The tests were run without relativity, also for Br and Kr.

These files are licensed under CC BY 4.0. Please name both sources.
