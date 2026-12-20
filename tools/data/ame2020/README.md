<!-- Copyright (C) 2026 Eric C. Brown for AIM-authored documentation; AME source attribution is stated below. -->

# AME2020 atomic mass source

`mass_1.mas20` is the official AME2020 electronic atomic-mass table, downloaded from the IAEA mirror at
<https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt>. Its SHA-256 is
`e8599c6d7f724fac91934e59f1b9de8fb8f63e820f4b39456b790665ed2a3307`.

The source file is retained unchanged so `tools/gen_nuclear_mass_table.py` can regenerate the complete offline C include.
The generated table contains one ground-state `(Z,A)` record for each AME2020 row with a calculable atomic mass;
its `#` markers are preserved as `AIM_NUCLEAR_MASS_FLAG_AME_ESTIMATED`. The raw file header names both AME2020
papers and says these file values are the unrounded version of the published values.

Required citations:

- W. J. Huang, M. Wang, F. G. Kondev, G. Audi, and S. Naimi, “The AME 2020 atomic mass evaluation (I). Evaluation
  of input data, and adjustment procedures,” *Chinese Physics C* **45**, 030002 (2021),
  <https://doi.org/10.1088/1674-1137/abddb0>.
- M. Wang, W. J. Huang, F. G. Kondev, G. Audi, and S. Naimi, “The AME 2020 atomic mass evaluation (II). Tables,
  graphs and references,” *Chinese Physics C* **45**, 030003 (2021), <https://doi.org/10.1088/1674-1137/abddaf>.
- D. Lunney, J. M. Pearson, and C. Thibault, “Recent trends in the determination of nuclear masses,”
  *Reviews of Modern Physics* **75**, 1021 (2003), <https://doi.org/10.1103/RevModPhys.75.1021>.

## License and attribution boundaries

The first pages of both AME2020 papers state that the published works may be used under the Creative Commons
Attribution 3.0 licence and require attribution to the authors and work, journal citation, and DOI on further
distribution. Part II contains the recommended mass values in Table I. The official article copies are
[Part I](https://www-nds.iaea.org/amdc/ame2020/AME2020-a.pdf) and
[Part II](https://cpc.ihep.ac.cn/fileZGWLC/journal/article/zgwlc/2021/3/PDF/The-Ame2020-3.pdf); the licence is
[CC BY 3.0](https://creativecommons.org/licenses/by/3.0/).

This published-article notice is distinct from the retained raw ASCII file. The `mass_1.mas20` header preserves
its source citation. The AMDC file-list page exposes the raw file and article PDFs, but neither the retained file
header nor that file-list page states a separate file-specific licence. This README does not assert an independent
licence for the raw ASCII file. Its bytes and embedded source notice remain unchanged.

`tools/gen_nuclear_mass_table.py` is original generator code under MIT; that code notice does not replace the
AME source attribution or label the upstream data as AIM-authored. The generated C include records the raw-file
digest and points back to this provenance note so distributions of the table retain the AME citations and the
published-table licence context.

The mass table gives atomic masses in unified atomic mass units and their standard uncertainties. AME2020 converts
atomic masses to nuclear masses using

`M_nuc = M_atom - Z m_e + B_e(Z)/c^2`,

with the approximate total-electron-binding formula

`B_e(Z) = 14.4381 Z^2.39 + 1.55468e-6 Z^5.35 eV`.

AME2020 notes that the precision of this correction is not well established. AIM therefore reports the AME/CODATA
propagated standard uncertainty separately from the electron-binding model RMS. The published Lunney–Pearson–Thibault
fit has a reported 150 eV RMS error through `Z=106`; AIM reports that RMS as a model diagnostic through that range,
not as a per-nuclide confidence interval or hard bound. For `Z>106`, the same correction formula is extrapolated and
the model RMS is unavailable (`NAN` plus `AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_MODEL_OUTSIDE_RANGE`). The exact
CODATA 2022 bare masses for the proton, deuteron, triton, helion and alpha particle take precedence over the AME
conversion for those five nuclides. The converted standard uncertainty combines the AME atomic-mass and CODATA
`m_e/u` standard-uncertainty components in quadrature; the data table does not provide their cross-source covariance.

The AME papers state that their electronic distribution is available at the AMDC site. The original AMDC file list
is <https://amdc.impcas.ac.cn/masstables/Ame2020/filel.html>.
