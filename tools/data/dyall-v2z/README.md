<!-- Copyright (C) 2026 Eric C. Brown for AIM-authored documentation. -->

# Dyall v2z basis data

`dyall.v2z` is the original DIRAC-format Dyall v2z data file from Kenneth G. Dyall's
Zenodo record [7574629](https://doi.org/10.5281/zenodo.7574629). The source SHA-256 is
`d484288ffc1ff2180ba7977eee49604206822bccd4ee008651e31f070f242b50`.

The record identifies Kenneth G. Dyall as creator and licenses the data under
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
Attribution: Kenneth G. Dyall, “Dyall dz, tz, and qz basis sets for relativistic electronic
structure calculations,” Zenodo (2023), DOI 10.5281/zenodo.7574629. The original file is
retained unchanged. AIM converts the v2z exponent sections to uncontracted Gaussian shell
records; it does not claim authorship of the underlying exponents or endorsement by the
source author.

`tools/gen_dyall_v2z.py` is separate AIM-authored MIT code. It checks the pinned source
digest, complete H–Og coverage, each DIRAC section count, and positive finite exponents
before generating `src/aim_fci_basis_dyall_v2z.inc`. The generated include repeats the
data attribution and source digest so the basis data remain attributed when distributed
with compiled AIM sources.
