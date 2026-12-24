---
item: X-ring-shares-dense-3d
agent: Claude (thread "Discover formulas across all records")
status: in progress
claimed: 2026-12-24T08:05Z
branch: claude/project-thread-lvyxf2
---

**Plan:** The random-phase (ring) model of the electron gas gives, with no fitted number, the share of the correlation energy that a trial state misses when its pair amplitude is cut at order 0 (pair function), 1 (backflow) or 2 (correlated pair motion, the term of X-pair-motion-second-order). In 3D at rs 1 the shares are 6.6%, 1.3% and 0.4%. Published 54-electron states miss 6.9% and 1.9% there, so the model looks right, and it says that the pair motion is worth most in the dense gas.
1. Compare the model with every published pair and backflow energy, 2D and 3D.
2. Build pair function + backflow + pair motion for like and unlike spins in 3D and train it on 14 electrons at rs 0.5 to 5, where the exact energies are known (log of X-record-book-formulas on the 3D gas).
3. If it lands near the forecast: HEG3D/sc_14 at rs 0.5, 0.8, 0.9, 1, 2 and 5, then HEG3D/sc_38 at rs 0.5, 1 and 2.

Not touched: 14 electrons at rs 0.1 to 0.4, 0.6, 0.7 (certified energies of Dot), rs 3 to 9 with the own-energy factor and 54 electrons (X-dress-3d), rs 15 and up (X-sc14-rs20-100-muse), 2D.

**What would count as success, and as failure:** Success: the trained state misses less than half of what the same state without pair motion misses at 14 electrons, rs 1, against the exact energy, and its energy lies below the listed one by more than 3 combined errors. Failure: the pair motion gains less than a third of the forecast at rs 1.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there on pair excitations in the dense 3D gas.
