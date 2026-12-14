/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IndicesRdm

open Finset Complex ComplexConjugate Matrix

namespace AimProofs.Indices.Mixed

variable {E P D : Type*} [Fintype E] [Fintype P] [Fintype D]

/-- A pure state of one particle from each of three distinguishable species,
with separate finite basis types for the three species. -/
def State (E P D : Type*) := E → P → D → ℂ

/-- The diagonal joint density on the product of the three species' basis spaces. -/
def jointDensity (Ψ : State E P D) (e : E) (p : P) (d : D) : ℝ :=
  Complex.normSq (Ψ e p d)

/-- Total joint probability (or squared norm, before normalisation). -/
noncomputable def jointMass (Ψ : State E P D) : ℝ :=
  ∑ e, ∑ p, ∑ d, jointDensity Ψ e p d

/-- The full pure-state 3-body density matrix on the tensor-product basis. -/
noncomputable def rdm3 (Ψ : State E P D) : Matrix (E × (P × D)) (E × (P × D)) ℂ :=
  Matrix.of fun (e, (p, d)) (e', (p', d')) => Ψ e p d * conj (Ψ e' p' d')

/-- Trace the distinguishable D species out of the full 3-body density matrix. -/
noncomputable def rdmEP (Ψ : State E P D) : Matrix (E × P) (E × P) ℂ :=
  Matrix.of fun (e, p) (e', p') => ∑ d, Ψ e p d * conj (Ψ e' p' d)

/-- Trace P and D out, leaving the one-body E-species reduced density matrix. -/
noncomputable def rdmE (Ψ : State E P D) : Matrix E E ℂ :=
  Matrix.of fun e e' => ∑ p, ∑ d, Ψ e p d * conj (Ψ e' p d)

omit [Fintype E] [Fintype P] [Fintype D] in
theorem rdm3_diagonal (Ψ : State E P D) (e : E) (p : P) (d : D) :
    rdm3 Ψ (e, (p, d)) (e, (p, d)) = (jointDensity Ψ e p d : ℂ) := by
  simp [rdm3, jointDensity, Complex.normSq_eq_conj_mul_self, mul_comm]

omit [Fintype E] [Fintype P] in
theorem rdm3_contract_D (Ψ : State E P D) (e e' : E) (p p' : P) :
    ∑ d, rdm3 Ψ (e, (p, d)) (e', (p', d)) = rdmEP Ψ (e, p) (e', p') := by
  simp [rdm3, rdmEP]

omit [Fintype E] in
theorem rdmEP_contract_P (Ψ : State E P D) (e e' : E) :
    ∑ p, rdmEP Ψ (e, p) (e', p) = rdmE Ψ e e' := by
  simp [rdmEP, rdmE]

theorem trace_rdm3 (Ψ : State E P D) :
    (rdm3 Ψ).trace = ∑ e, ∑ p, ∑ d, Ψ e p d * conj (Ψ e p d) := by
  simp [Matrix.trace, Matrix.diag, rdm3]
  rw [Fintype.sum_prod_type]
  simp_rw [Fintype.sum_prod_type]

theorem trace_rdmEP (Ψ : State E P D) :
    (rdmEP Ψ).trace = ∑ e, ∑ p, ∑ d, Ψ e p d * conj (Ψ e p d) := by
  rw [Matrix.trace, Fintype.sum_prod_type]
  simp [rdmEP]

theorem trace_rdmE (Ψ : State E P D) :
    (rdmE Ψ).trace = ∑ e, ∑ p, ∑ d, Ψ e p d * conj (Ψ e p d) := by
  rw [Matrix.trace]
  simp [rdmE]

theorem jointMass_eq_complex (Ψ : State E P D) :
    (jointMass Ψ : ℂ) = ∑ e, ∑ p, ∑ d, Ψ e p d * conj (Ψ e p d) := by
  simp [jointMass, jointDensity, Complex.normSq_eq_conj_mul_self, mul_comm]

theorem trace_rdm3_eq_jointMass (Ψ : State E P D) :
    (rdm3 Ψ).trace = (jointMass Ψ : ℂ) := by
  rw [trace_rdm3, ← jointMass_eq_complex]

theorem trace_rdmEP_eq_jointMass (Ψ : State E P D) :
    (rdmEP Ψ).trace = (jointMass Ψ : ℂ) := by
  rw [trace_rdmEP, ← jointMass_eq_complex]

theorem trace_rdmE_eq_jointMass (Ψ : State E P D) :
    (rdmE Ψ).trace = (jointMass Ψ : ℂ) := by
  rw [trace_rdmE, ← jointMass_eq_complex]

end AimProofs.Indices.Mixed
