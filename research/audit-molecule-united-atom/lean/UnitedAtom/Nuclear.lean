import UnitedAtom.Smooth

/-! # Exact arithmetic for the nuclear repulsion, and what a certificate proves

A certificate stores each nucleus as whole numbers (coordinates in units of `10⁻²⁵` bohr, which holds every
official decimal exactly) and, for each pair, a whole number `k` with `k² d² ≤ 10²⁴`, so `k / 10¹² ≤ 1/d`.
`check` is integer arithmetic only. -/

namespace UnitedAtom

/-- `k² d² ≤ s²` with `s, d > 0` gives `k / s ≤ 1 / d`: the rational distance bound. -/
theorem inv_dist_floor {k s d : ℝ} (hs : 0 < s) (hd : 0 < d)
    (h : k ^ 2 * d ^ 2 ≤ s ^ 2) : k / s ≤ d⁻¹ := by
  have : k * d ≤ s := abs_le_of_sq_le_sq' (by nlinarith) hs.le |>.2
  rw [div_le_iff₀ hs, inv_mul_eq_div, le_div_iff₀ hd]
  exact this

/-- A lower bound `num / den` for one atom: nuclear charge `Z`, spin sector `up`, `dn`. -/
structure AtomRow where
  Z : ℕ
  up : ℕ
  dn : ℕ
  num : ℤ
  den : ℕ
deriving DecidableEq

structure Cert where
  name : String
  atom : AtomRow
  nuclei : List (ℕ × ℤ × ℤ × ℤ)
  ks : List (List ℕ)
  num : ℤ
  den : ℕ

namespace Cert

variable (c : Cert)

abbrev n : ℕ := c.nuclei.length
def zn (A : Fin c.n) : ℕ := (c.nuclei.get A).1
def k (A B : Fin c.n) : ℕ := (c.ks.getD A []).getD B 0
/-- Squared distance in units of `10⁻⁵⁰` bohr². -/
def d2 (A B : Fin c.n) : ℤ :=
  let a := (c.nuclei.get A).2; let b := (c.nuclei.get B).2
  (a.1 - b.1) ^ 2 + (a.2.1 - b.2.1) ^ 2 + (a.2.2 - b.2.2) ^ 2

/-- Nuclear charges and positions (in bohr) as the real-number objects of the energy form. -/
noncomputable def Z (A : Fin c.n) : ℝ := c.zn A
noncomputable def R (A : Fin c.n) : E3 :=
  let a := (c.nuclei.get A).2
  !₂[(a.1 : ℝ) / 10 ^ 25, (a.2.1 : ℝ) / 10 ^ 25, (a.2.2 : ℝ) / 10 ^ 25]

/-- `10¹²` times the certified lower bound for the nuclear repulsion. -/
def rep : ℕ := ∑ A : Fin c.n, ∑ B : Fin c.n, if A < B then c.zn A * c.zn B * c.k A B else 0

def check : Bool :=
  decide (∀ A B : Fin c.n, A < B → 0 < c.d2 A B ∧ (c.k A B : ℤ) ^ 2 * c.d2 A B ≤ 10 ^ 74) &&
  decide (∑ A, c.zn A = c.atom.Z ∧ 0 < c.atom.Z ∧ 0 < c.atom.den ∧ 0 < c.den ∧
    c.num * c.atom.den * 10 ^ 12 ≤ (c.atom.num * 10 ^ 12 + c.rep * c.atom.den) * c.den)

theorem dist_sq (A B : Fin c.n) : dist (c.R A) (c.R B) ^ 2 = (c.d2 A B : ℝ) / 10 ^ 50 := by
  rw [EuclideanSpace.dist_eq, Real.sq_sqrt (by positivity)]
  simp only [R, d2, Fin.sum_univ_three, Real.dist_eq, sq_abs]
  simp
  ring

theorem rep_le (h : ∀ A B : Fin c.n, A < B → 0 < c.d2 A B ∧ (c.k A B : ℤ) ^ 2 * c.d2 A B ≤ 10 ^ 74) :
    (c.rep : ℝ) / 10 ^ 12 ≤ nuclear c.Z c.R := by
  unfold rep nuclear
  push_cast
  simp only [Finset.sum_div]
  refine Finset.sum_le_sum fun A _ => Finset.sum_le_sum fun B _ => ?_
  split_ifs with hAB
  · obtain ⟨h0, h1⟩ := h A B hAB
    have h0' : (0 : ℝ) < c.d2 A B := by exact_mod_cast h0
    have h1' : (c.k A B : ℝ) ^ 2 * c.d2 A B ≤ 10 ^ 74 := by exact_mod_cast h1
    have hd := c.dist_sq A B
    have hpos : 0 < dist (c.R A) (c.R B) := by
      refine lt_of_le_of_ne dist_nonneg fun h => ?_
      rw [← h] at hd
      have : (0 : ℝ) < c.d2 A B / 10 ^ 50 := by positivity
      rw [← hd] at this
      simp at this
    have := inv_dist_floor (k := c.k A B) (s := 10 ^ 12) (by positivity) hpos (by
      rw [hd, ← mul_div_assoc, div_le_iff₀ (by positivity)]
      calc _ ≤ _ := h1'
        _ = _ := by norm_num)
    rw [mul_div_assoc]
    exact mul_le_mul_of_nonneg_left this (by positivity)
  · simp

end Cert

/-- Electrons `0, …, up-1` have spin up, the others spin down. -/
def labels (up dn : ℕ) : Fin (up + dn) → Bool := fun i => decide (i.val < up)

/-- The statement that `num / den` is a lower bound for this atom, over every admissible wave function. -/
def AtomRow.Holds (a : AtomRow) : Prop :=
  ∀ φ : Config (a.up + a.dn) → ℂ, Admissible (labels a.up a.dn) φ →
    (a.num / a.den : ℝ) * normSq φ ≤ atomForm a.Z φ

/-- The statement that `num / den` is a lower bound for the molecule, nuclear repulsion included. -/
def Cert.Holds (c : Cert) : Prop :=
  ∀ ψ : Config (c.atom.up + c.atom.dn) → ℂ, Admissible (labels c.atom.up c.atom.dn) ψ →
    (c.num / c.den : ℝ) * normSq ψ ≤ molForm c.Z c.R ψ

/-- **A certificate that passes `check` is a proof**, given the bound for its atom. -/
theorem Cert.sound (c : Cert) (h : c.check = true) (ha : c.atom.Holds) : c.Holds := by
  intro ψ hψ
  simp only [check, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨hd, hZ, hZ0, hden, hden', htot⟩ := h
  have hZr : ∑ A, c.Z A = (c.atom.Z : ℝ) := by unfold Z; exact_mod_cast hZ
  have h1 := molecule_floor (labels c.atom.up c.atom.dn) c.Z c.R (fun A => by unfold Z; positivity)
    (by rw [hZr]; exact_mod_cast hZ0) (L := c.atom.num / c.atom.den) (c.rep_le hd)
    (by rw [hZr]; exact ha) hψ
  refine le_trans (mul_le_mul_of_nonneg_right ?_ (MeasureTheory.integral_nonneg fun x => by positivity)) h1
  have e1 : (0 : ℝ) < c.atom.den := by exact_mod_cast hden
  have e2 : (0 : ℝ) < c.den := by exact_mod_cast hden'
  have e3 : (c.num : ℝ) * c.atom.den * 10 ^ 12 ≤
      (c.atom.num * 10 ^ 12 + c.rep * c.atom.den) * c.den := by exact_mod_cast htot
  rw [div_add_div _ _ e1.ne' (by positivity), div_le_div_iff₀ e2 (by positivity)]
  linarith

end UnitedAtom
