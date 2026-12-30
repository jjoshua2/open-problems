import Mathlib

/-! # The abstract convex transfer of a lower bound

`q` is the energy form of the atom on a domain `D`, `U A` are norm-preserving maps that keep the domain
(the translations to the nuclei), and `qmol` is assumed to be the weighted sum of the transported atomic forms.
Nothing here knows about Coulomb forces; `UnitedAtom.Coulomb` proves that assumption for real molecules. -/

namespace UnitedAtom

theorem convex_transfer {H ι : Type*} [SeminormedAddCommGroup H] [Fintype ι]
    (D : Set H) (q qmol : H → ℝ) (U : ι → H → H) (w : ι → ℝ) (L c : ℝ)
    (hw : ∀ A, 0 ≤ w A) (hw1 : ∑ A, w A = 1)
    (hUD : ∀ A, ∀ ψ ∈ D, U A ψ ∈ D) (hUn : ∀ A, ∀ ψ ∈ D, ‖U A ψ‖ = ‖ψ‖)
    (hmol : ∀ ψ ∈ D, qmol ψ = ∑ A, w A * q (U A ψ) + c * ‖ψ‖ ^ 2)
    (hq : ∀ φ ∈ D, L * ‖φ‖ ^ 2 ≤ q φ) :
    ∀ ψ ∈ D, (L + c) * ‖ψ‖ ^ 2 ≤ qmol ψ := by
  intro ψ hψ
  have h : ∑ A, w A * (L * ‖ψ‖ ^ 2) ≤ ∑ A, w A * q (U A ψ) :=
    Finset.sum_le_sum fun A _ => mul_le_mul_of_nonneg_left
      (by simpa [hUn A ψ hψ] using hq _ (hUD A ψ hψ)) (hw A)
  rw [← Finset.sum_mul, hw1, one_mul] at h
  rw [hmol ψ hψ, add_mul]
  linarith

end UnitedAtom
