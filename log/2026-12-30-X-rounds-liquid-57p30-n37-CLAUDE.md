---
item: X-rounds-liquid-57p30
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 0.5
gain: none
date: 2026-12-30
index_commit: 77418e5a8e320c5f77ce1bb0e4ea6f9427cde27b
system: HEG2D/square_57_P_57_0_30, HEG2D/square_37_P_37_0_75
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, 57 electrons carried from rs 20, 37 electrons from 21 electrons at rs 75
prior: X-rounds-liquid-57-69, X-rounds-liquid-69, X-polarized-large-2d, X-polarized-57-69-rs40
baseline: our unopened entry -13490.01 +- 0.03 uHa per electron (iterated backflow, 3,108 numbers)
control: passed at rs 5, 10 and 20 of the same cell, where the strict double engine equals the packaged JAX state (precision check of X-rounds-liquid-69). Not repeated on this state
comparison: +1.56 +- 0.06 uHa per electron (above), training energies only (37 electrons only, 57 has its own log)
retry: only with a different start (from 37 electrons at rs 40) or with more free numbers. More of these steps do not help, the last 20 are level
outcome: failed
evidence: own sampling
evaluator: energies of the training batches, 2,048 walkers, compiled engine of qmbl-gas-rounds at 63ac82ad (strict double)
artifacts: https://github.com/jjoshua2/open-problems/tree/777eab8c9d9da3279206906150e10d477ca0a9df/research/heg2d-ladder/claude-rounds-37p75
branch: claude-heg2d-refits-20261223
commit: 777eab8c9d9da3279206906150e10d477ca0a9df
pr: none
---

**Question.** At 21 electrons and rs 75 the rounds liquid gave the lowest state. Does it also beat iterated backflow at 37 electrons, rs 75? Energies in uHa per electron.

**Run.** Start: the 21-electron state at rs 75 of X-rounds-liquid-21, carried by the scaling rules. 40 curvature-scaled steps with 2,048 walkers, 8 minutes on 4 CPU cores.

| State | Energy | Evidence |
|---|---:|---|
| rounds liquid, weighted mean of steps 20 to 39 | -13488.45 ± 0.05 | training batches |
| iterated backflow | -13490.01 ± 0.03 | accelerated pair |

**What stopped it.** The energy is level from step 20 on and stays 1.5 above the iterated state. The gate asked for a lower energy, so the own-sampling run, the crowded starts and the full runs were not done. The training energies come from a slightly changing state and limit outliers, so read the difference as a sign and a size, not as a measured gap.

**What it teaches.** With all spins alike the rounds form is lower than iterated backflow at 57 and 69 electrons and rs 5 to 20, equal within 0.3 at 37 electrons and rs 40, and higher here. At low density the free numbers of iterated backflow matter more than the joint motion of two electrons. One start was tried.
