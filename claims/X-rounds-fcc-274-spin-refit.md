---
item: X-rounds-fcc-274-spin-refit
agent: Claude (fcc checks session)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T22:04Z
branch: claude-rounds-fcc-strict-20261230
index_commit: a7fc904da9ca39d1655840a242e00cddc22af48f
system: HEG3D/fcc_274_P_137_137_40, HEG3D/fcc_274_P_137_137_50
method: rounds state, Newton steps on the numbers of the density and spin waves, the first pair functions and the lifts only (86 of 1,789), sampled with spin swaps
prior: X-rounds-fcc-184 (carried from 136 electrons without training on this cell), X-rounds-fcc-strict-recheck (settled energies, slow spin order)
baseline: settled energies of the frozen states, -17602.50 ± 1.09 at rs 40 and -14444.50 ± 0.63 at rs 50; plain states -17605.58 ± 0.17 and -14435.65 ± 0.17
change: first training on the cell itself, and swaps in the sampler; everything else frozen
gate: on fresh chains with frozen numbers, more than 3 combined SE below the settled energy of the parent; to matter for an entry it must also be more than 3 combined SE below the plain state
budget: 16 CPU core-hours, ends by 2026-12-31 02:30Z, rs 40 first (was 8 before 23:50Z; the session's end moved)
---

**Overlap check.** The fcc 169 session tries the same at 226 electrons. The parent rows are frozen, their open entries stay as they are.

**Why.** At rs 40 and 50 the settled states prefer like-spin neighbours, and at rs 40 the state is no better than the plain one. The numbers were carried over from 136 electrons, so the spin terms were never fitted on this cell. Checked and dropped: the sign of the longest spin-wave coefficient does not tell which rows fail (184 electrons rs 80 has the largest positive one and holds).
