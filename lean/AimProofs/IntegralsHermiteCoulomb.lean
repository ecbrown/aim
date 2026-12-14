/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IntegralsBoys

/-! The Hermite Coulomb recursion of the integral code gives the partial derivatives of the Boys function of the
squared distance. -/

namespace AimProofs.Integrals

open Real

/-- Raising one Cartesian order `k` times, starting from the family `b` indexed by the auxiliary order `n`:
`R_{k+1}^n = x R_k^{n+1} + k R_{k-1}^{n+1}`. -/
def rlift (x : ℝ) (b : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, n => b n
  | 1, n => x * rlift x b 0 (n + 1)
  | k + 2, n => x * rlift x b (k + 1) (n + 1) + (k + 1) * rlift x b k (n + 1)

lemma rlift_succ (x : ℝ) (b : ℕ → ℝ) (k n : ℕ) :
    rlift x b (k + 1) n = x * rlift x b k (n + 1) + k * rlift x b (k - 1) (n + 1) := by
  cases k with
  | zero => simp [rlift]
  | succ k => simp [rlift]

/-- A derivative in another variable that raises `n` with a constant factor passes through the recursion. -/
lemma hasDerivAt_rlift_other (x c s : ℝ) (b : ℕ → ℝ → ℝ)
    (hb : ∀ n, HasDerivAt (b n) (c * b (n + 1) s) s) (k n : ℕ) :
    HasDerivAt (fun s => rlift x (fun m => b m s) k n) (c * rlift x (fun m => b m s) k (n + 1)) s := by
  induction k using Nat.strong_induction_on generalizing n with
  | _ k ih =>
    match k with
    | 0 => exact hb n
    | 1 =>
      refine ((ih 0 (by omega) (n + 1)).const_mul x).congr_deriv ?_
      simp only [rlift]; ring
    | k + 2 =>
      refine (((ih (k + 1) (by omega) (n + 1)).const_mul x).add
        ((ih k (by omega) (n + 1)).const_mul ((k : ℝ) + 1))).congr_deriv ?_
      simp only [rlift]; ring

/-- If differentiating the starting family multiplies by the variable and raises `n`, then differentiating the
recursion raises the Cartesian order. -/
lemma hasDerivAt_rlift (s : ℝ) (b : ℕ → ℝ → ℝ) (hb : ∀ n, HasDerivAt (b n) (s * b (n + 1) s) s) (k n : ℕ) :
    HasDerivAt (fun s => rlift s (fun m => b m s) k n) (rlift s (fun m => b m s) (k + 1) n) s := by
  induction k using Nat.strong_induction_on generalizing n with
  | _ k ih =>
    match k with
    | 0 => exact hb n
    | 1 =>
      refine ((hasDerivAt_id s).mul (ih 0 (by omega) (n + 1))).congr_deriv ?_
      simp only [rlift, id]; push_cast; ring
    | k + 2 =>
      refine (((hasDerivAt_id s).mul (ih (k + 1) (by omega) (n + 1))).add
        ((ih k (by omega) (n + 1)).const_mul ((k : ℝ) + 1))).congr_deriv ?_
      rw [rlift_succ s _ (k + 2) n]
      simp only [id, show k + 2 - 1 = k + 1 from rfl]; push_cast; ring

lemma iteratedDeriv_rlift (b : ℕ → ℝ → ℝ) (hb : ∀ n s, HasDerivAt (b n) (s * b (n + 1) s) s) (k n : ℕ) :
    iteratedDeriv k (b n) = fun s => rlift s (fun m => b m s) k n := by
  induction k with
  | zero => funext s; simp [rlift]
  | succ k ih =>
    rw [iteratedDeriv_succ, ih]
    exact funext fun s => (hasDerivAt_rlift s b (fun m => hb m s) k n).deriv

/-- The starting values `(-2θ)^n F_n(θ (x² + y² + z²))`. -/
noncomputable def rseed (θ : ℝ) (n : ℕ) (x y z : ℝ) : ℝ := (-2 * θ) ^ n * boys n (θ * (x ^ 2 + y ^ 2 + z ^ 2))

/-- The Hermite Coulomb value `R^n_{tuv}` built by the recursion: `z` first, then `y`, then `x`. -/
noncomputable def hermiteR (θ : ℝ) (n t u v : ℕ) (x y z : ℝ) : ℝ :=
  rlift x (fun m => rlift y (fun m' => rlift z (fun m'' => rseed θ m'' x y z) v m') u m) t n

lemma hasDerivAt_rseed_aux (θ : ℝ) (n : ℕ) (g : ℝ → ℝ) (s : ℝ) (hg : HasDerivAt g (2 * s) s) :
    HasDerivAt (fun s => (-2 * θ) ^ n * boys n (θ * g s))
      (s * ((-2 * θ) ^ (n + 1) * boys (n + 1) (θ * g s))) s := by
  refine (((hasDerivAt_boys n (θ * g s)).comp s (hg.const_mul θ)).const_mul ((-2 * θ) ^ n)).congr_deriv ?_
  rw [pow_succ]; ring

lemma hasDerivAt_rseed_x (θ : ℝ) (n : ℕ) (x y z : ℝ) :
    HasDerivAt (fun x => rseed θ n x y z) (x * rseed θ (n + 1) x y z) x :=
  hasDerivAt_rseed_aux θ n (fun x => x ^ 2 + y ^ 2 + z ^ 2) x
    (by simpa using ((hasDerivAt_pow 2 x).add_const (y ^ 2)).add_const (z ^ 2))

lemma hasDerivAt_rseed_y (θ : ℝ) (n : ℕ) (x y z : ℝ) :
    HasDerivAt (fun y => rseed θ n x y z) (y * rseed θ (n + 1) x y z) y :=
  hasDerivAt_rseed_aux θ n (fun y => x ^ 2 + y ^ 2 + z ^ 2) y
    (by simpa using ((hasDerivAt_pow 2 y).const_add (x ^ 2)).add_const (z ^ 2))

lemma hasDerivAt_rseed_z (θ : ℝ) (n : ℕ) (x y z : ℝ) :
    HasDerivAt (fun z => rseed θ n x y z) (z * rseed θ (n + 1) x y z) z :=
  hasDerivAt_rseed_aux θ n (fun z => x ^ 2 + y ^ 2 + z ^ 2) z
    (by simpa using (hasDerivAt_pow 2 z).const_add (x ^ 2 + y ^ 2))

/-- The recursion computes `∂x^t ∂y^u ∂z^v` of `(-2θ)^n F_n(θ r²)`. -/
theorem hermiteR_eq_iteratedDeriv (θ : ℝ) (n t u v : ℕ) (x y z : ℝ) :
    hermiteR θ n t u v x y z
      = iteratedDeriv t (fun x => iteratedDeriv u (fun y =>
          iteratedDeriv v (fun z => rseed θ n x y z) z) y) x := by
  have hz : ∀ x y m, iteratedDeriv v (fun z => rseed θ m x y z) z
      = rlift z (fun m'' => rseed θ m'' x y z) v m := fun x y m =>
    congrFun (iteratedDeriv_rlift (fun m z => rseed θ m x y z)
      (fun m z => hasDerivAt_rseed_z θ m x y z) v m) z
  have hy : ∀ x m, iteratedDeriv u (fun y => rlift z (fun m'' => rseed θ m'' x y z) v m) y
      = rlift y (fun m' => rlift z (fun m'' => rseed θ m'' x y z) v m') u m := fun x m =>
    congrFun (iteratedDeriv_rlift (fun m y => rlift z (fun m'' => rseed θ m'' x y z) v m)
      (fun m y => hasDerivAt_rlift_other z y y (fun m y => rseed θ m x y z)
        (fun m => hasDerivAt_rseed_y θ m x y z) v m) u m) y
  have hx := congrFun (iteratedDeriv_rlift
    (fun m x => rlift y (fun m' => rlift z (fun m'' => rseed θ m'' x y z) v m') u m)
    (fun m x => hasDerivAt_rlift_other y x x (fun m x => rlift z (fun m'' => rseed θ m'' x y z) v m)
      (fun m => hasDerivAt_rlift_other z x x (fun m x => rseed θ m x y z)
        (fun m => hasDerivAt_rseed_x θ m x y z) v m) u m) t n) x
  simp only [hz, hy]
  exact hx.symm

/-- The three reductions the code applies, each to the first non-zero Cartesian order. -/
theorem hermiteR_recursion_x (θ : ℝ) (n t u v : ℕ) (x y z : ℝ) :
    hermiteR θ n (t + 1) u v x y z
      = x * hermiteR θ (n + 1) t u v x y z + t * hermiteR θ (n + 1) (t - 1) u v x y z :=
  rlift_succ _ _ _ _

theorem hermiteR_recursion_y (θ : ℝ) (n u v : ℕ) (x y z : ℝ) :
    hermiteR θ n 0 (u + 1) v x y z
      = y * hermiteR θ (n + 1) 0 u v x y z + u * hermiteR θ (n + 1) 0 (u - 1) v x y z := by
  simp only [hermiteR, rlift]
  exact rlift_succ _ _ _ _

theorem hermiteR_recursion_z (θ : ℝ) (n v : ℕ) (x y z : ℝ) :
    hermiteR θ n 0 0 (v + 1) x y z
      = z * hermiteR θ (n + 1) 0 0 v x y z + v * hermiteR θ (n + 1) 0 0 (v - 1) x y z := by
  simp only [hermiteR, rlift]
  exact rlift_succ _ _ _ _

/-- The recursion is linear in its starting family, so a derivative in another variable passes through it. -/
lemma hasDerivAt_rlift_base (x s : ℝ) (b : ℕ → ℝ → ℝ) (b' : ℕ → ℝ) (hb : ∀ n, HasDerivAt (b n) (b' n) s)
    (k n : ℕ) : HasDerivAt (fun s => rlift x (fun m => b m s) k n) (rlift x b' k n) s := by
  induction k using Nat.strong_induction_on generalizing n with
  | _ k ih =>
    match k with
    | 0 => exact hb n
    | 1 => exact (ih 0 (by omega) (n + 1)).const_mul x
    | k + 2 =>
      exact ((ih (k + 1) (by omega) (n + 1)).const_mul x).add
        ((ih k (by omega) (n + 1)).const_mul ((k : ℝ) + 1))

/-- Each partial derivative raises the corresponding order. -/
theorem hasDerivAt_hermiteR_x (θ : ℝ) (n t u v : ℕ) (x y z : ℝ) :
    HasDerivAt (fun x => hermiteR θ n t u v x y z) (hermiteR θ n (t + 1) u v x y z) x :=
  hasDerivAt_rlift x (fun m x => rlift y (fun m' => rlift z (fun m'' => rseed θ m'' x y z) v m') u m)
    (fun m => hasDerivAt_rlift_other y x x (fun m x => rlift z (fun m'' => rseed θ m'' x y z) v m)
      (fun m => hasDerivAt_rlift_other z x x (fun m x => rseed θ m x y z)
        (fun m => hasDerivAt_rseed_x θ m x y z) v m) u m) t n

theorem hasDerivAt_hermiteR_y (θ : ℝ) (n t u v : ℕ) (x y z : ℝ) :
    HasDerivAt (fun y => hermiteR θ n t u v x y z) (hermiteR θ n t (u + 1) v x y z) y :=
  hasDerivAt_rlift_base x y (fun m y => rlift y (fun m' => rlift z (fun m'' => rseed θ m'' x y z) v m') u m) _
    (fun m => hasDerivAt_rlift y (fun m y => rlift z (fun m'' => rseed θ m'' x y z) v m)
      (fun m => hasDerivAt_rlift_other z y y (fun m y => rseed θ m x y z)
        (fun m => hasDerivAt_rseed_y θ m x y z) v m) u m) t n

theorem hasDerivAt_hermiteR_z (θ : ℝ) (n t u v : ℕ) (x y z : ℝ) :
    HasDerivAt (fun z => hermiteR θ n t u v x y z) (hermiteR θ n t u (v + 1) x y z) z :=
  hasDerivAt_rlift_base x z (fun m z => rlift y (fun m' => rlift z (fun m'' => rseed θ m'' x y z) v m') u m) _
    (fun m => hasDerivAt_rlift_base y z (fun m z => rlift z (fun m'' => rseed θ m'' x y z) v m) _
      (fun m => hasDerivAt_rlift z (fun m z => rseed θ m x y z)
        (fun m => hasDerivAt_rseed_z θ m x y z) v m) u m) t n

end AimProofs.Integrals
