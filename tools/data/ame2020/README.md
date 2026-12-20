# AME2020 atomic mass source

`mass_1.mas20` is the official AME2020 electronic atomic-mass table, downloaded from the IAEA mirror at
<https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt>. Its SHA-256 is
`e8599c6d7f724fac91934e59f1b9de8fb8f63e820f4b39456b790665ed2a3307`.

The source file is retained so `tools/gen_nuclear_mass_table.py` can regenerate the complete offline C include.
The generated table contains one ground-state `(Z,A)` record for each AME2020 row with a calculable atomic mass;
its `#` markers are preserved as `AIM_NUCLEAR_MASS_FLAG_AME_ESTIMATED`. The IAEA/AMDC distribution page asks
users to cite the AME papers rather than the electronic file. The AME2020 papers are published as Open Access
under Creative Commons Attribution 3.0, which permits adaptation with attribution; see the publisher pages below.

Required citations:

- W. J. Huang, M. Wang, F. G. Kondev, G. Audi, and S. Naimi, “The AME 2020 atomic mass evaluation (I). Evaluation
  of input data, and adjustment procedures,” *Chinese Physics C* **45**, 030002 (2021),
  <https://doi.org/10.1088/1674-1137/abddb0>.
- M. Wang, W. J. Huang, F. G. Kondev, G. Audi, and S. Naimi, “The AME 2020 atomic mass evaluation (II). Tables,
  graphs and references,” *Chinese Physics C* **45**, 030003 (2021), <https://doi.org/10.1088/1674-1137/abddaf>.
- D. Lunney, J. M. Pearson, and C. Thibault, “Recent trends in the determination of nuclear masses,”
  *Reviews of Modern Physics* **75**, 1021 (2003), <https://doi.org/10.1103/RevModPhys.75.1021>.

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

The AME papers state that their electronic distribution is available at the AMDC site. The AME2020 Part II publisher
page identifies its Open Access reuse terms as Creative Commons Attribution 3.0 and allows derivative works with
attribution. This attribution is retained here; the AMDC file-list page does not provide a separate file-specific
license notice. The original AMDC file list is <https://amdc.impcas.ac.cn/masstables/Ame2020/filel.html>.
