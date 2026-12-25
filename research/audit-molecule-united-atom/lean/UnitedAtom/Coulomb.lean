import Mathlib

/-! # The transfer for the true Coulomb energy form in the continuum

Electrons move in `ℝ³` without any basis. A wave function of the sector with `N_up`, `N_dn` electrons is
a complex function of `N` positions that changes sign under every exchange of equal spins; `σ` says
which electrons are up. The only assumption of `molecule_floor` is a lower bound for the atom. -/

open MeasureTheory
open scoped BigOperators

namespace UnitedAtom

abbrev E3 := EuclideanSpace ℝ (Fin 3)
abbrev Config (N : ℕ) := Fin N → E3

variable {N : ℕ}

/-- `½ ∑ᵢ |∇ᵢ ψ|²` at a point. -/
noncomputable def kin (ψ : Config N → ℂ) (x : Config N) : ℝ :=
  (1 / 2) * ∑ i : Fin N, ∑ a : Fin 3,
    ‖fderiv ℝ ψ x (Pi.single i (EuclideanSpace.single a (1 : ℝ)))‖ ^ 2

/-- `∑_{i<j} 1/|xᵢ - xⱼ|`. -/
noncomputable def ee (x : Config N) : ℝ :=
  ∑ i : Fin N, ∑ j : Fin N, if i < j then (dist (x i) (x j))⁻¹ else 0

/-- `∑ᵢ 1/|xᵢ - R|`. -/
noncomputable def en (R : E3) (x : Config N) : ℝ := ∑ i : Fin N, (dist (x i) R)⁻¹

/-- Wave functions on which every term of the energy is a convergent integral. -/
structure Admissible (σ : Fin N → Bool) (ψ : Config N → ℂ) : Prop where
  diff : Differentiable ℝ ψ
  anti : ∀ π : Equiv.Perm (Fin N), (∀ i, σ (π i) = σ i) →
    ∀ x, ψ (fun i => x (π i)) = (Equiv.Perm.sign π : ℤ) * ψ x
  int_norm : Integrable fun x => ‖ψ x‖ ^ 2
  int_kin : Integrable (kin ψ)
  int_ee : Integrable fun x => ee x * ‖ψ x‖ ^ 2
  int_en : ∀ R, Integrable fun x => en R x * ‖ψ x‖ ^ 2

noncomputable def normSq (ψ : Config N → ℂ) : ℝ := ∫ x, ‖ψ x‖ ^ 2

/-- Energy form of `N` electrons around one nucleus of charge `Z` at the origin. -/
noncomputable def atomForm (Z : ℝ) (ψ : Config N → ℂ) : ℝ :=
  (∫ x, kin ψ x) + (∫ x, ee x * ‖ψ x‖ ^ 2) - Z * ∫ x, en 0 x * ‖ψ x‖ ^ 2

/-- `∑_{A<B} Z_A Z_B / |R_A - R_B|`. -/
noncomputable def nuclear {n : ℕ} (Z : Fin n → ℝ) (R : Fin n → E3) : ℝ :=
  ∑ A : Fin n, ∑ B : Fin n, if A < B then Z A * Z B * (dist (R A) (R B))⁻¹ else 0

/-- Energy form of the molecule, nuclear repulsion included. -/
noncomputable def molForm {n : ℕ} (Z : Fin n → ℝ) (R : Fin n → E3) (ψ : Config N → ℂ) : ℝ :=
  (∫ x, kin ψ x) + (∫ x, ee x * ‖ψ x‖ ^ 2) - ∑ A, Z A * (∫ x, en (R A) x * ‖ψ x‖ ^ 2)
    + nuclear Z R * normSq ψ

/-- Move all electrons together, so that the point `R` becomes the origin. -/
def shift (R : E3) (ψ : Config N → ℂ) : Config N → ℂ := fun x => ψ (x + fun _ => R)

theorem kin_shift (R : E3) (ψ : Config N → ℂ) (x) : kin (shift R ψ) x = kin ψ (x + fun _ => R) := by
  unfold kin shift
  simp only [fderiv_comp_add_right]

theorem ee_shift (R : E3) (x : Config N) : ee (x + fun _ => R) = ee x := by
  simp [ee]

theorem en_shift (R S : E3) (x : Config N) : en (S + R) (x + fun _ => R) = en S x := by
  simp [en]

theorem normSq_shift (R : E3) (ψ : Config N → ℂ) : normSq (shift R ψ) = normSq ψ :=
  integral_add_right_eq_self (fun x => ‖ψ x‖ ^ 2) (fun _ : Fin N => R)

/-- Translations keep the domain and the spin sector. -/
theorem Admissible.shift {σ : Fin N → Bool} {ψ : Config N → ℂ} (h : Admissible σ ψ) (R : E3) :
    Admissible σ (shift R ψ) where
  diff := h.diff.comp (differentiable_id.add_const _)
  anti π hπ x := by
    have := h.anti π hπ (x + fun _ => R)
    unfold UnitedAtom.shift
    exact this
  int_norm := h.int_norm.comp_add_right (fun _ => R)
  int_kin := by
    have := h.int_kin.comp_add_right (fun _ : Fin N => R)
    exact this.congr (.of_forall fun x => (kin_shift R ψ x).symm)
  int_ee := by
    have := h.int_ee.comp_add_right (fun _ : Fin N => R)
    exact this.congr (.of_forall fun x => by simp only [ee_shift]; rfl)
  int_en S := by
    have := (h.int_en (S + R)).comp_add_right (fun _ : Fin N => R)
    exact this.congr (.of_forall fun x => by simp only [en_shift]; rfl)

/-- The atom seen from nucleus `R`: kinetic energy and repulsion do not change, the nucleus moves. -/
theorem atomForm_shift (Z : ℝ) (R : E3) (ψ : Config N → ℂ) :
    atomForm Z (shift R ψ) =
      (∫ x, kin ψ x) + (∫ x, ee x * ‖ψ x‖ ^ 2) - Z * ∫ x, en R x * ‖ψ x‖ ^ 2 := by
  have h1 := integral_add_right_eq_self (μ := volume) (kin ψ) (fun _ : Fin N => R)
  have h2 := integral_add_right_eq_self (μ := volume) (fun x => ee x * ‖ψ x‖ ^ 2) (fun _ : Fin N => R)
  have h3 := integral_add_right_eq_self (μ := volume) (fun x => en R x * ‖ψ x‖ ^ 2) (fun _ : Fin N => R)
  have h4 : ∀ x : Config N, en R (x + fun _ => R) = en 0 x := fun x => by
    simpa using en_shift R 0 x
  simp only [ee_shift, h4] at h2 h3
  unfold atomForm
  simp only [kin_shift]
  rw [← h1, ← h2, ← h3]
  rfl

/-- **The united-atom identity**, exact, for every function: the molecule is the weighted sum of translated
atoms that carry the whole nuclear charge, plus the nuclear repulsion. -/
theorem united_atom_identity {n : ℕ} (Z : Fin n → ℝ) (R : Fin n → E3) (hZ : ∑ A, Z A ≠ 0)
    (ψ : Config N → ℂ) :
    molForm Z R ψ =
      ∑ A, (Z A / ∑ B, Z B) * atomForm (∑ B, Z B) (shift (R A) ψ) + nuclear Z R * normSq ψ := by
  simp only [atomForm_shift, molForm]
  congr 1
  simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.sum_div]
  rw [div_self hZ, one_mul]
  congr 1
  refine Finset.sum_congr rfl fun A _ => ?_
  field_simp

/-- **Lower bound for the molecule** from a lower bound `L` for the atom in the same spin sector and a lower
bound `V` for the nuclear repulsion. -/
theorem molecule_floor {n : ℕ} (σ : Fin N → Bool) (Z : Fin n → ℝ) (R : Fin n → E3)
    (hZ : ∀ A, 0 ≤ Z A) (hZ0 : 0 < ∑ A, Z A) {L V : ℝ} (hV : V ≤ nuclear Z R)
    (hatom : ∀ φ : Config N → ℂ, Admissible σ φ → L * normSq φ ≤ atomForm (∑ A, Z A) φ)
    {ψ : Config N → ℂ} (hψ : Admissible σ ψ) :
    (L + V) * normSq ψ ≤ molForm Z R ψ := by
  rw [united_atom_identity Z R hZ0.ne' ψ]
  have hn : 0 ≤ normSq ψ := integral_nonneg fun x => by positivity
  have h : ∑ A, (Z A / ∑ B, Z B) * (L * normSq ψ) ≤
      ∑ A, (Z A / ∑ B, Z B) * atomForm (∑ B, Z B) (shift (R A) ψ) :=
    Finset.sum_le_sum fun A _ => mul_le_mul_of_nonneg_left
      (by simpa [normSq_shift] using hatom _ (hψ.shift (R A))) (div_nonneg (hZ A) hZ0.le)
  rw [← Finset.sum_mul, ← Finset.sum_div, div_self hZ0.ne', one_mul] at h
  nlinarith [mul_le_mul_of_nonneg_right hV hn]

end UnitedAtom
