import Mathlib

/-! # Going down one step in `S_z` does not lose a lower bound

Derived from the commutation relation alone. `V` is any space of spin wave functions with an inner
product (it need not be complete), `Sm`, `Sp`, `Sz` are the total spin operators on it, and `B` is the
energy as a sesquilinear form that does not see the spin. -/

namespace UnitedAtom

open scoped ComplexConjugate InnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]

/-- `Sp` and `Sm` are adjoint, `[Sp, Sm] = 2 Sz`, and the form `B` commutes with both. -/
structure SpinForm (Sp Sm Sz : V →ₗ[ℂ] V) (B : V → V → ℂ) : Prop where
  adj : ∀ φ ψ, ⟪Sm φ, ψ⟫_ℂ = ⟪φ, Sp ψ⟫_ℂ
  comm : ∀ ψ, Sp (Sm ψ) - Sm (Sp ψ) = (2 : ℂ) • Sz ψ
  form : ∀ φ ψ, B (Sm φ) ψ = B φ (Sp ψ)
  smul : ∀ (c : ℂ) φ ψ, B φ (c • ψ) = c * B φ ψ

/-- `S² = S₋S₊ + S_z² + S_z`. -/
noncomputable def casimir (Sp Sm Sz : V →ₗ[ℂ] V) (ψ : V) : V := Sm (Sp ψ) + Sz (Sz ψ) + Sz ψ

variable {Sp Sm Sz : V →ₗ[ℂ] V} {B : V → V → ℂ}

theorem raise_lower (h : SpinForm Sp Sm Sz B) {ψ : V} {S M : ℝ} (hM : Sz ψ = (M : ℂ) • ψ)
    (hS : casimir Sp Sm Sz ψ = ((S * (S + 1) : ℝ) : ℂ) • ψ) :
    Sp (Sm ψ) = ((S * (S + 1) - M * (M - 1) : ℝ) : ℂ) • ψ := by
  have h1 := h.comm ψ
  unfold casimir at hS
  rw [hM, map_smul, hM] at hS
  rw [hM] at h1
  have h2 : Sm (Sp ψ) = ((S * (S + 1) : ℝ) : ℂ) • ψ - (M : ℂ) • ψ - (M : ℂ) • (M : ℂ) • ψ := by
    rw [← hS]; abel
  rw [sub_eq_iff_eq_add] at h1
  rw [h1, h2]
  push_cast
  module

theorem norm_lower (h : SpinForm Sp Sm Sz B) {ψ : V} {S M : ℝ} (hM : Sz ψ = (M : ℂ) • ψ)
    (hS : casimir Sp Sm Sz ψ = ((S * (S + 1) : ℝ) : ℂ) • ψ) :
    ‖Sm ψ‖ ^ 2 = (S * (S + 1) - M * (M - 1)) * ‖ψ‖ ^ 2 := by
  have : (⟪Sm ψ, Sm ψ⟫_ℂ) = ((S * (S + 1) - M * (M - 1) : ℝ) : ℂ) * ⟪ψ, ψ⟫_ℂ := by
    rw [h.adj, raise_lower h hM hS, inner_smul_right]
  have := congrArg Complex.re this
  rwa [Complex.re_ofReal_mul, ← RCLike.re_eq_complex_re, inner_self_eq_norm_sq,
    inner_self_eq_norm_sq] at this

/-- A part `ψ` of total spin `S ≥ M > 0`: its lowered copy is not zero and has the same energy per norm, so a
floor for the lowered copy is a floor for `ψ`. -/
theorem spin_step (h : SpinForm Sp Sm Sz B) {ψ : V} {S M L : ℝ} (hM0 : 0 < M) (hSM : M ≤ S)
    (hM : Sz ψ = (M : ℂ) • ψ) (hS : casimir Sp Sm Sz ψ = ((S * (S + 1) : ℝ) : ℂ) • ψ)
    (hL : L * ‖Sm ψ‖ ^ 2 ≤ (B (Sm ψ) (Sm ψ)).re) : L * ‖ψ‖ ^ 2 ≤ (B ψ ψ).re := by
  have hc : 0 < S * (S + 1) - M * (M - 1) := by nlinarith
  rw [h.form, raise_lower h hM hS, h.smul, Complex.re_ofReal_mul, norm_lower h hM hS] at hL
  have : (S * (S + 1) - M * (M - 1)) * (L * ‖ψ‖ ^ 2) ≤
      (S * (S + 1) - M * (M - 1)) * (B ψ ψ).re := by linarith
  exact le_of_mul_le_mul_left this hc

/-- The lowered copy lies in the sector `M - 1`. -/
theorem lower_sector (hz : ∀ ψ, Sz (Sm ψ) - Sm (Sz ψ) = -Sm ψ) {ψ : V} {M : ℝ}
    (hM : Sz ψ = (M : ℂ) • ψ) : Sz (Sm ψ) = ((M - 1 : ℝ) : ℂ) • Sm ψ := by
  have := hz ψ
  rw [hM, map_smul, sub_eq_iff_eq_add] at this
  rw [this]; push_cast; module

/-- A state of the sector `M` is a finite sum of parts with different total spin. If the parts are orthogonal,
both in the inner product and in the energy, a floor for every state of the sector `M - 1` is a floor for it. -/
theorem sector_step {ι : Type*} [Fintype ι] (h : SpinForm Sp Sm Sz B)
    (hz : ∀ ψ, Sz (Sm ψ) - Sm (Sz ψ) = -Sm ψ) {M L : ℝ} (hM0 : 0 < M)
    (hfloor : ∀ φ : V, Sz φ = ((M - 1 : ℝ) : ℂ) • φ → L * ‖φ‖ ^ 2 ≤ (B φ φ).re)
    (S : ι → ℝ) (part : ι → V) (ψ : V) (hSM : ∀ i, M ≤ S i)
    (hM : ∀ i, Sz (part i) = (M : ℂ) • part i)
    (hS : ∀ i, casimir Sp Sm Sz (part i) = ((S i * (S i + 1) : ℝ) : ℂ) • part i)
    (hnorm : ‖ψ‖ ^ 2 = ∑ i, ‖part i‖ ^ 2) (hB : (B ψ ψ).re = ∑ i, (B (part i) (part i)).re) :
    L * ‖ψ‖ ^ 2 ≤ (B ψ ψ).re := by
  rw [hnorm, hB, Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ =>
    spin_step h hM0 (hSM i) (hM i) (hS i) (hfloor _ (lower_sector hz (hM i)))

end UnitedAtom
