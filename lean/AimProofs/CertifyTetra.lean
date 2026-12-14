/- Copyright (C) 2026 Eric Brown -/
/-
A certificate for the Gaussian-sum variant of the 1.8.0 toy (`dev/toylc`, `toylc_gsum`, preset `tetra`): four
spherical Gaussians with positive dyadic weights, exponents and centres. In the default build the Lean kernel accepts
isolating boxes about the eleven critical points the toy lists: in each box exactly one critical point, nondegenerate, of
the listed type, within 1/100000 of the listed point. That there are no other critical points needs a subdivision tree,
whose kernel check is long and kept out of the default build (`optional-tetra/`); `census_of_tree` states what an
accepted tree gives. The boxes and the tree come from an untrusted generator; the kernel computes every enclosure.
-/
import AimProofs.CertifyWide

open Matrix Set

namespace AimProofs.Certify.Tetra

/-- The preset `tetra`: weights, exponents and centres. -/
def model : GModel 4 3 :=
  ⟨![1, 7/8, 9/8, 3/4], ![5/4, 3/2, 11/8, 13/8],
    ![![0, 0, 0], ![9/4, 1/8, -1/16], ![17/16, 31/16, 3/16], ![19/16, 11/16, 29/16]]⟩

/-- The function of the model written out. -/
theorem model_f_eq (x : Fin 3 → ℝ) :
    model.f x = Real.exp (-(5/4 * (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2)))
      + 7/8 * Real.exp (-(3/2 * ((x 0 - 9/4) ^ 2 + (x 1 - 1/8) ^ 2 + (x 2 + 1/16) ^ 2)))
      + 9/8 * Real.exp (-(11/8 * ((x 0 - 17/16) ^ 2 + (x 1 - 31/16) ^ 2 + (x 2 - 3/16) ^ 2)))
      + 3/4 * Real.exp (-(13/8 * ((x 0 - 19/16) ^ 2 + (x 1 - 11/16) ^ 2 + (x 2 - 29/16) ^ 2))) := by
  simp [GModel.f, gsum, gfac, GModel.rw', GModel.rα, GModel.rA, rv, model, Fin.sum_univ_four, Fin.sum_univ_three]
  ring_nf

/-- The smallest box holding the centres. -/
def domain : QBox 3 := ⟨![(0), (0), (-1/16)], ![(9/4), (31/16), (29/16)]⟩

theorem domain_accepted : Wide.checkDomain model domain = true := by decide +kernel

/-- The isolating box of listed point 0 used by the subdivision tree (maximum). -/
def box0 : KCert 3 :=
  ⟨⟨![(-10043/65536), (-1255/8192), (-5099/32768)], ![(10437/65536), (1305/8192), (5141/32768)]⟩,
    ![![(-81/200), (-1/250), (-1/1000)], ![(-1/250), (-81/200), (-1/1000)], ![(-1/1000), (-1/1000), (-2/5)]],
    ![![(37/50), (33/50), (-1/10)], ![(-67/100), (37/50), (-1/10)], ![(1/100), (7/50), (99/100)]]⟩

/-- The isolating box of listed point 1 used by the subdivision tree (maximum). -/
def box1 : KCert 3 :=
  ⟨⟨![(138513/65536), (-17/8192), (-3139/16384)], ![(155579/65536), (16931/65536), (2255/32768)]⟩,
    ![![(-391/1000), (1/250), (1/500)], ![(1/250), (-193/500), (-1/1000)], ![(1/500), (-1/1000), (-381/1000)]],
    ![![(87/100), (49/100), (2/25)], ![(-47/100), (87/100), (-17/100)], ![(-4/25), (11/100), (49/50)]]⟩

/-- The isolating box of listed point 2 used by the subdivision tree (maximum). -/
def box2 : KCert 3 :=
  ⟨⟨![(59329/65536), (116359/65536), (2105/65536)], ![(79809/65536), (136839/65536), (22585/65536)]⟩,
    ![![(-13/40), (-1/1000), (0)], ![(-1/1000), (-331/1000), (1/1000)], ![(0), (1/1000), (-13/40)]],
    ![![(69/100), (19/100), (7/10)], ![(-23/100), (97/100), (-1/25)], ![(-69/100), (-13/100), (71/100)]]⟩

/-- The isolating box of listed point 3 used by the subdivision tree (maximum). -/
def box3 : KCert 3 :=
  ⟨⟨![(69173/65536), (36755/65536), (109539/65536)], ![(2695/2048), (26911/32768), (126605/65536)]⟩,
    ![![(-411/1000), (0), (-3/1000)], ![(0), (-52/125), (7/1000)], ![(-3/1000), (7/1000), (-429/1000)]],
    ![![(91/100), (39/100), (13/100)], ![(-8/25), (87/100), (-37/100)], ![(-13/50), (3/10), (23/25)]]⟩

/-- The isolating box of listed point 4 used by the subdivision tree (bond point). -/
def box4 : KCert 3 :=
  ⟨⟨![(37781/32768), (6969/65536), (-2777/65536)], ![(79531/65536), (10939/65536), (149/8192)]⟩,
    ![![(227/500), (19/200), (-11/250)], ![(19/200), (-1613/1000), (-111/1000)], ![(-11/250), (-111/1000), (-583/500)]],
    ![![(1), (-1/25), (1/25)], ![(1/20), (97/100), (-11/50)], ![(-3/100), (11/50), (97/100)]]⟩

/-- The isolating box of listed point 5 used by the subdivision tree (bond point). -/
def box5 : KCert 3 :=
  ⟨⟨![(4355/8192), (60709/65536), (5965/65536)], ![(18377/32768), (1957/2048), (7879/65536)]⟩,
    ![![(-687/1000), (601/1000), (7/200)], ![(601/1000), (67/1000), (59/500)], ![(7/200), (59/500), (-959/1000)]],
    ![![(79/100), (12/25), (-19/50)], ![(-47/100), (87/100), (3/25)], ![(39/100), (9/100), (23/25)]]⟩

/-- The isolating box of listed point 6 used by the subdivision tree (bond point). -/
def box6 : KCert 3 :=
  ⟨⟨![(107341/65536), (30339/32768), (1913/32768)], ![(13617/8192), (62273/65536), (2711/32768)]⟩,
    ![![(-737/1000), (-757/1000), (-7/100)], ![(-757/1000), (-117/1000), (161/1000)], ![(-7/100), (161/1000), (-511/500)]],
    ![![(81/100), (-11/20), (19/100)], ![(14/25), (83/100), (-1/100)], ![(-3/20), (3/25), (49/50)]]⟩

/-- The isolating box of listed point 7 used by the subdivision tree (bond point). -/
def box7 : KCert 3 :=
  ⟨⟨![(5909/8192), (8771/16384), (7245/8192)], ![(47487/65536), (35299/65536), (58175/65536)]⟩,
    ![![(-184/125), (-1389/1000), (1753/1000)], ![(-1389/1000), (-6277/1000), (327/100)], ![(1753/1000), (327/100), (-1719/1000)]],
    ![![(7/25), (-81/100), (51/100)], ![(21/25), (47/100), (29/100)], ![(-47/100), (7/20), (81/100)]]⟩

/-- The isolating box of listed point 8 used by the subdivision tree (bond point). -/
def box8 : KCert 3 :=
  ⟨⟨![(36393/32768), (9769/8192), (34735/32768)], ![(74381/65536), (79747/65536), (71065/65536)]⟩,
    ![![(-927/1000), (-81/1000), (23/500)], ![(-81/1000), (-511/1000), (-697/1000)], ![(23/500), (-697/1000), (-13/125)]],
    ![![(19/20), (31/100), (3/50)], ![(-21/100), (77/100), (-3/5)], ![(-6/25), (14/25), (4/5)]]⟩

/-- The isolating box of listed point 9 used by the subdivision tree (ring point). -/
def box9 : KCert 3 :=
  ⟨⟨![(76399/65536), (36779/65536), (1363/32768)], ![(9837/8192), (9769/16384), (5023/65536)]⟩,
    ![![(779/1000), (27/200), (-13/200)], ![(27/200), (31/25), (349/1000)], ![(-13/200), (349/1000), (-168/125)]],
    ![![(97/100), (23/100), (1/25)], ![(-11/50), (97/100), (-13/100)], ![(-7/100), (3/25), (99/100)]]⟩

/-- The isolating box of listed point 10 used by the subdivision tree (ring point). -/
def box10 : KCert 3 :=
  ⟨⟨![(48669/65536), (39397/65536), (55605/65536)], ![(12221/16384), (39611/65536), (13955/16384)]⟩,
    ![![(-49/200), (2481/1000), (-319/1000)], ![(2481/1000), (45/8), (-3223/1000)], ![(-319/1000), (-3223/1000), (1853/1000)]],
    ![![(41/50), (27/100), (51/100)], ![(-9/20), (17/20), (27/100)], ![(-9/25), (-9/20), (41/50)]]⟩

/-- A small box about listed point 0 (maximum). -/
def tight0 : KCert 3 :=
  ⟨⟨![(1571/524288), (25619/8388608), (10811/16777216)], ![(1575/524288), (25683/8388608), (10939/16777216)]⟩,
    ![![(-81/200), (-1/250), (-1/1000)], ![(-1/250), (-81/200), (-1/1000)], ![(-1/1000), (-1/1000), (-2/5)]],
    ![![(37/50), (33/50), (-1/10)], ![(-67/100), (37/50), (-1/10)], ![(1/100), (7/50), (99/100)]]⟩

/-- A small box about listed point 1 (maximum). -/
def tight1 : KCert 3 :=
  ⟨⟨![(9410941/4194304), (268725/2097152), (-514967/8388608)], ![(9410949/4194304), (268729/2097152), (-514951/8388608)]⟩,
    ![![(-391/1000), (1/250), (1/500)], ![(1/250), (-193/500), (-1/1000)], ![(1/500), (-1/1000), (-381/1000)]],
    ![![(87/100), (49/100), (2/25)], ![(-47/100), (87/100), (-17/100)], ![(-4/25), (11/100), (49/50)]]⟩

/-- A small box about listed point 2 (maximum). -/
def tight2 : KCert 3 :=
  ⟨⟨![(8904819/8388608), (32409233/16777216), (1580185/8388608)], ![(8904883/8388608), (32409361/16777216), (1580249/8388608)]⟩,
    ![![(-13/40), (-1/1000), (0)], ![(-1/1000), (-331/1000), (1/1000)], ![(0), (1/1000), (-13/40)]],
    ![![(69/100), (19/100), (7/10)], ![(-23/100), (97/100), (-1/25)], ![(-69/100), (-13/100), (71/100)]]⟩

/-- A small box about listed point 3 (maximum). -/
def tight3 : KCert 3 :=
  ⟨⟨![(19892775/16777216), (11593817/16777216), (30226399/16777216)], ![(19892903/16777216), (11593945/16777216), (30226527/16777216)]⟩,
    ![![(-411/1000), (0), (-3/1000)], ![(0), (-52/125), (7/1000)], ![(-3/1000), (7/1000), (-429/1000)]],
    ![![(91/100), (39/100), (13/100)], ![(-8/25), (87/100), (-37/100)], ![(-13/50), (3/10), (23/25)]]⟩

/-- A small box about listed point 4 (bond point). -/
def tight4 : KCert 3 :=
  ⟨⟨![(19851923/16777216), (2292163/16777216), (-12689/1048576)], ![(19852051/16777216), (2292291/16777216), (-12681/1048576)]⟩,
    ![![(227/500), (19/200), (-11/250)], ![(19/200), (-1613/1000), (-111/1000)], ![(-11/250), (-111/1000), (-583/500)]],
    ![![(1), (-1/25), (1/25)], ![(1/20), (97/100), (-11/50)], ![(-3/100), (11/50), (97/100)]]⟩

/-- A small box about listed point 5 (bond point). -/
def tight5 : KCert 3 :=
  ⟨⟨![(9163959/16777216), (15786595/16777216), (221489/2097152)], ![(9163991/16777216), (15786627/16777216), (221493/2097152)]⟩,
    ![![(-687/1000), (601/1000), (7/200)], ![(601/1000), (67/1000), (59/500)], ![(7/200), (59/500), (-959/1000)]],
    ![![(79/100), (12/25), (-19/50)], ![(-47/100), (87/100), (3/25)], ![(39/100), (9/100), (23/25)]]⟩

/-- A small box about listed point 6 (bond point). -/
def tight6 : KCert 3 :=
  ⟨⟨![(27683449/16777216), (15737779/16777216), (147967/2097152)], ![(27683481/16777216), (15737811/16777216), (147971/2097152)]⟩,
    ![![(-737/1000), (-757/1000), (-7/100)], ![(-757/1000), (-117/1000), (161/1000)], ![(-7/100), (161/1000), (-511/500)]],
    ![![(81/100), (-11/20), (19/100)], ![(14/25), (83/100), (-1/100)], ![(-3/20), (3/25), (49/50)]]⟩

/-- A small box about listed point 7 (bond point). -/
def tight7 : KCert 3 :=
  ⟨⟨![(12129041/16777216), (9008939/16777216), (7432643/8388608)], ![(12129169/16777216), (9009067/16777216), (7432707/8388608)]⟩,
    ![![(-184/125), (-1389/1000), (219/125)], ![(-1389/1000), (-1569/250), (327/100)], ![(219/125), (327/100), (-1719/1000)]],
    ![![(7/25), (-81/100), (51/100)], ![(21/25), (47/100), (29/100)], ![(-47/100), (7/20), (81/100)]]⟩

/-- A small box about listed point 8 (bond point). -/
def tight8 : KCert 3 :=
  ⟨⟨![(9418685/8388608), (20210925/16777216), (17988327/16777216)], ![(9418749/8388608), (20211053/16777216), (17988455/16777216)]⟩,
    ![![(-927/1000), (-81/1000), (23/500)], ![(-81/1000), (-511/1000), (-697/1000)], ![(23/500), (-697/1000), (-13/125)]],
    ![![(19/20), (31/100), (3/50)], ![(-21/100), (77/100), (-3/5)], ![(-6/25), (14/25), (4/5)]]⟩

/-- A small box about listed point 9 (ring point). -/
def tight9 : KCert 3 :=
  ⟨⟨![(19852047/16777216), (2427365/4194304), (495921/8388608)], ![(19852079/16777216), (2427373/4194304), (495937/8388608)]⟩,
    ![![(779/1000), (27/200), (-13/200)], ![(27/200), (31/25), (349/1000)], ![(-13/200), (349/1000), (-168/125)]],
    ![![(97/100), (23/100), (1/25)], ![(-11/50), (97/100), (-13/100)], ![(-7/100), (3/25), (99/100)]]⟩

/-- A small box about listed point 10 (ring point). -/
def tight10 : KCert 3 :=
  ⟨⟨![(12486681/16777216), (10112989/16777216), (14262391/16777216)], ![(12486809/16777216), (10113117/16777216), (14262519/16777216)]⟩,
    ![![(-49/200), (2481/1000), (-319/1000)], ![(2481/1000), (45/8), (-3223/1000)], ![(-319/1000), (-3223/1000), (1853/1000)]],
    ![![(41/50), (27/100), (51/100)], ![(-9/20), (17/20), (27/100)], ![(-9/25), (-9/20), (41/50)]]⟩

/-- The boxes of the tree, in the order of the listed points. -/
def boxAt : Fin 11 → KCert 3 :=
  ![box0, box1, box2, box3, box4, box5, box6, box7, box8, box9, box10]

/-- The small boxes, in the same order. -/
def tightAt : Fin 11 → KCert 3 :=
  ![tight0, tight1, tight2, tight3, tight4, tight5, tight6, tight7, tight8, tight9, tight10]

/-- The boxes of the tree as a list. -/
def boxes : List (KCert 3) := List.ofFn boxAt

/-- The small boxes as a list. -/
def tight : List (KCert 3) := List.ofFn tightAt

/-- The critical points as the toy lists them (`TOY_LC.md`, decimal, found in floating point). -/
def listed : Fin 11 → Fin 3 → ℚ :=
  ![![(3000273853749/10^15), (3057846224479/10^15), (648211644959/10^15)],
    ![(2243744117808705/10^15), (128139032355625/10^15), (-61387893465944/10^15)],
    ![(1061540964696042/10^15), (1931744635854697/10^15), (188376558683645/10^15)],
    ![(1185705601305819/10^15), (691049133780063/10^15), (1801637583639336/10^15)],
    ![(1183270643732850/10^15), (136627367827086/10^15), (-12097345334534/10^15)],
    ![(546215484019266/10^15), (940955340008546/10^15), (105615136134901/10^15)],
    ![(1650063113318982/10^15), (938045663837400/10^15), (70557132225765/10^15)],
    ![(722950997994290/10^15), (536978394723800/10^15), (886043884232559/10^15)],
    ![(1122798589970824/10^15), (1204668841156504/10^15), (1072191651893472/10^15)],
    ![(1183275145184734/10^15), (578729891865481/10^15), (59119364037790/10^15)],
    ![(744267989429522/10^15), (602784918297923/10^15), (850108574710123/10^15)]]

/-- The listed types as numbers of negative Hessian eigenvalues: four maxima, five bond points, two ring points. -/
def types : Fin 11 → ℕ := ![3, 3, 3, 3, 2, 2, 2, 2, 2, 1, 1]

theorem types_count : (Finset.univ.filter fun k => types k = 3).card = 4 ∧
    (Finset.univ.filter fun k => types k = 2).card = 5 ∧ (Finset.univ.filter fun k => types k = 1).card = 2 ∧
    (Finset.univ.filter fun k => types k = 0).card = 0 := by decide

/-- The kernel accepts the boxes of the tree. -/
theorem boxes_accepted : (Wide.field model).checkBoxes boxes = true := by decide +kernel

/-- The kernel accepts the small boxes. -/
theorem tight_accepted : (Wide.field model).checkBoxes tight = true := by decide +kernel

/-- Each small box holds its listed point, has sides at most `1/100000` and lies in the box of the tree. -/
theorem tight_data : ∀ k : Fin 11,
    (∀ i, (tightAt k).B.lo i ≤ listed k i ∧ listed k i ≤ (tightAt k).B.hi i) ∧
    (∀ i, (tightAt k).B.hi i - (tightAt k).B.lo i ≤ 1 / 100000) ∧
    (∀ i, (boxAt k).B.lo i ≤ (tightAt k).B.lo i ∧ (tightAt k).B.hi i ≤ (boxAt k).B.hi i) := by decide +kernel

/-- The types the checker reads in the small boxes are the listed ones. -/
theorem tight_types : ∀ k : Fin 11, (Wide.field model).neg (tightAt k) = types k ∧
    (Wide.field model).pos (tightAt k) = 3 - types k := by decide +kernel

/-- The box test of `Certify.Certificate.check`, with `Certify.Iv.exp`, rejects the small boxes about the first two
maxima. -/
theorem narrow_exp_rejects : (tight0.checkZero model, tight1.checkZero model) = (false, false) := by decide +kernel

/-- **Eleven critical points.** The sum of Gaussians has eleven distinct critical points, the `k`-th in the `k`-th
small box, where it is the only one, and so within `1/100000` of the listed point in every coordinate, nondegenerate,
with the listed numbers of negative and positive Hessian eigenvalues. Nothing here excludes critical points outside the
small boxes. -/
theorem eleven_critical_points :
    ∃ z : Fin 11 → (Fin 3 → ℝ), Function.Injective z ∧ ∀ k, z k ∈ (tightAt k).B.set ∧ fderiv ℝ model.f (z k) = 0 ∧
      (∀ x ∈ (tightAt k).B.set, fderiv ℝ model.f x = 0 → x = z k) ∧
      (∀ i, |z k i - listed k i| ≤ 1 / 100000) ∧ (model.hess (z k)).det ≠ 0 ∧
      ∃ hH : (model.hess (z k)).IsHermitian, numNeg hH = types k ∧ numPos hH = 3 - types k := by
  obtain ⟨z, inj, each⟩ := Wide.sound_boxes model tight tight_accepted
  have len : tight.length = 11 := List.length_ofFn
  refine ⟨fun k => z (Fin.cast len.symm k), inj.comp (Fin.cast_injective _), fun k => ?_⟩
  have get : tight.get (Fin.cast len.symm k) = tightAt k := List.get_ofFn _ _
  obtain ⟨h1, uniq, h3, h4, hH, h5, h6⟩ := each (Fin.cast len.symm k)
  rw [get] at h1 uniq h5 h6
  obtain ⟨d1, d2, -⟩ := tight_data k
  refine ⟨h1, h3, uniq, fun i => ?_, h4, hH, h6.trans (tight_types k).1, h5.trans (tight_types k).2⟩
  have a := h1 i
  have b := d1 i
  have c : ((tightAt k).B.hi i : ℝ) - (tightAt k).B.lo i ≤ 1 / 100000 := by
    have := Rat.cast_le (K := ℝ).2 (d2 i)
    push_cast at this
    exact this
  have l : ((tightAt k).B.lo i : ℝ) ≤ listed k i := Rat.cast_le.2 b.1
  have u : (listed k i : ℝ) ≤ (tightAt k).B.hi i := Rat.cast_le.2 b.2
  rw [abs_le]
  constructor <;> linarith [a.1, a.2]

/-- **What an accepted tree adds**: if the kernel accepts a subdivision tree over the domain with the boxes of the tree,
the eleven points are all the critical points of the sum on all of space. -/
theorem census_of_tree (T : Tree 3) (ht : (Wide.field model).checkTree boxes domain T = true) :
    {x | fderiv ℝ model.f x = 0}.ncard = 11 ∧
    ∃ z : Fin 11 → (Fin 3 → ℝ), Function.Injective z ∧ (∀ x, fderiv ℝ model.f x = 0 ↔ x ∈ range z) ∧
      ∀ k, (∀ i, |z k i - listed k i| ≤ 1 / 100000) ∧ (model.hess (z k)).det ≠ 0 ∧
        ∃ hH : (model.hess (z k)).IsHermitian, numNeg hH = types k ∧ numPos hH = 3 - types k := by
  obtain ⟨n, cover, each⟩ := Wide.sound model ⟨domain, boxes, T⟩ domain_accepted boxes_accepted ht
  obtain ⟨z, inj, f⟩ := eleven_critical_points
  refine ⟨n.trans List.length_ofFn, z, inj, fun x => ⟨fun e => ?_, fun ⟨k, h⟩ => h ▸ (f k).2.1⟩, fun k => (f k).2.2.2⟩
  obtain ⟨K, hK, hx⟩ := cover x e
  obtain ⟨j, rfl⟩ := List.mem_ofFn.1 hK
  obtain ⟨y, -, -, uniq, -⟩ := each (boxAt j) hK
  have zj : z j ∈ (boxAt j).B.set := fun i => by
    have a := (f j).1 i
    have b := (tight_data j).2.2 i
    exact ⟨(Rat.cast_le.2 b.1).trans a.1, a.2.trans (Rat.cast_le.2 b.2)⟩
  exact ⟨j, (uniq (z j) zj (f j).2.1).trans (uniq x hx e).symm⟩

end AimProofs.Certify.Tetra
