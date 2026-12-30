import UnitedAtom.Convex
import UnitedAtom.Spin
import UnitedAtom.Data

/-! # All registered molecules at once -/

namespace UnitedAtom

theorem count : certs.length = 213 ∧ atomRows.length = 18 := by decide +kernel

/-- Every certificate passes the integer check, and its atom is one of the 18 rows. -/
theorem all_checked : certs.all (fun c => c.check && atomRows.contains c.atom) = true := by
  decide +kernel

/-- **If the 18 atomic lower bounds hold, all 213 registered molecular lower bounds hold.** -/
theorem all_molecules (h : ∀ a ∈ atomRows, a.Holds) : ∀ c ∈ certs, c.Holds := by
  intro c hc
  have := List.all_eq_true.mp all_checked c hc
  simp only [Bool.and_eq_true, List.contains_iff_mem] at this
  exact c.sound this.1 (h _ this.2)

end UnitedAtom
