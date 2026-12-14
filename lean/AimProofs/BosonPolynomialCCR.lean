/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.Algebra.Polynomial.Derivative

/-!
An algebraic Bargmann polynomial representation of bosonic creation and annihilation
operators. Polynomials are finite-support vectors with the unnormalized monomial basis:
creation is multiplication by `X i`, annihilation is formal partial differentiation.
The commutation relations hold on this polynomial domain. Hilbert-space Fock operator
domains require a separate analytic construction.
-/

namespace AimProofs.BosonPolynomialCCR

noncomputable section

variable {ι R : Type*} [CommRing R]

/-- Concrete one-mode polynomial representation: `a†` multiplies by `X`, and `a`
is the formal polynomial derivative. -/
def oneModeCreate (p : Polynomial R) : Polynomial R := Polynomial.X * p

def oneModeAnnihilate (p : Polynomial R) : Polynomial R := Polynomial.derivative p

theorem oneModeCCR (p : Polynomial R) :
    oneModeAnnihilate (oneModeCreate p) - oneModeCreate (oneModeAnnihilate p) = p := by
  change Polynomial.derivative (Polynomial.X * p) -
    Polynomial.X * Polynomial.derivative p = p
  rw [Polynomial.derivative_mul, Polynomial.derivative_X]
  ring

abbrev State (ι R : Type*) [CommSemiring R] := MvPolynomial ι R

def create (i : ι) (p : State ι R) : State ι R := MvPolynomial.X i * p

def annihilate (i : ι) (p : State ι R) : State ι R := MvPolynomial.pderiv i p

/-- The algebraic bosonic CCR: `[a_i, a†_j] p = δᵢⱼ p`. -/
theorem annihilate_create_commutator [DecidableEq ι] (i j : ι) (p : State ι R) :
    annihilate i (create j p) - create j (annihilate i p) =
      if i = j then p else 0 := by
  by_cases hij : i = j
  · subst j
    rw [ite_eq_left rfl]
    change MvPolynomial.pderiv i (MvPolynomial.X i * p) -
      MvPolynomial.X i * MvPolynomial.pderiv i p = p
    calc
      _ = (MvPolynomial.pderiv i (MvPolynomial.X i)) * p +
          MvPolynomial.X i * MvPolynomial.pderiv i p -
          MvPolynomial.X i * MvPolynomial.pderiv i p := by
        rw [MvPolynomial.pderiv_mul]
      _ = p := by simp
  · have hji : j ≠ i := fun hji => hij hji.symm
    have hcomm : annihilate i (create j p) - create j (annihilate i p) = 0 := by
      change MvPolynomial.pderiv i (MvPolynomial.X j * p) -
        MvPolynomial.X j * MvPolynomial.pderiv i p = 0
      rw [MvPolynomial.pderiv_mul, MvPolynomial.pderiv_X_of_ne hji]
      simp
    rw [ite_eq_right hij]
    exact hcomm

/-- Creation operators commute, including for distinct modes and species. -/
theorem create_commute (i j : ι) (p : State ι R) :
    create i (create j p) = create j (create i p) := by
  change MvPolynomial.X i * (MvPolynomial.X j * p) =
    MvPolynomial.X j * (MvPolynomial.X i * p)
  calc
    _ = (MvPolynomial.X i * MvPolynomial.X j) * p := by rw [mul_assoc]
    _ = (MvPolynomial.X j * MvPolynomial.X i) * p := by
      rw [mul_comm (MvPolynomial.X i) (MvPolynomial.X j)]
    _ = _ := by rw [mul_assoc]

/-- Annihilation operators commute, including for distinct modes and species. -/
theorem annihilate_commute (i j : ι) (p : State ι R) :
    annihilate i (annihilate j p) = annihilate j (annihilate i p) := by
  change MvPolynomial.pderiv i (MvPolynomial.pderiv j p) =
    MvPolynomial.pderiv j (MvPolynomial.pderiv i p)
  exact MvPolynomial.pderiv_comm i j p

/-- Different labels, including distinct species-mode pairs, have zero mixed commutator. -/
theorem distinct_label_commutator_zero [DecidableEq ι] (i j : ι) (p : State ι R) (hij : i ≠ j) :
    annihilate i (create j p) - create j (annihilate i p) = 0 := by
  rw [annihilate_create_commutator]
  simp [hij]

/-- Specialization to explicit species-mode labels. -/
theorem distinct_species_or_mode_commutator_zero
    {Species Mode : Type*} [DecidableEq Species] [DecidableEq Mode]
    (s t : Species) (m n : Mode) (p : State (Species × Mode) R)
    (h : (s, m) ≠ (t, n)) :
    annihilate (s, m) (create (t, n) p) -
      create (t, n) (annihilate (s, m) p) = 0 :=
  distinct_label_commutator_zero (s, m) (t, n) p h

end

end AimProofs.BosonPolynomialCCR
