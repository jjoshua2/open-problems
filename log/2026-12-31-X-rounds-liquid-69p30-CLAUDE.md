---
item: X-rounds-liquid-69p30
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: refit
core_hours: 2.5
gain: none
date: 2026-12-31
index_commit: 7a8d92eb19106abaae36779a389650413f079acb
system: HEG2D/square_69_P_69_0_30
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, carried from 57 electrons at rs 30
prior: X-rounds-liquid-57p30, X-rounds-liquid-69, X-polarized-large-2d
baseline: #444 -31956.51 +- 0.16 uHa per electron (iterated backflow, one accelerated run)
control: passed, state.py and the compiled engine agree within 4e-9 in log psi, every sign
comparison: -0.28 +- 0.24 uHa per electron, 1.2 standard errors
retry: not with this form at rs 30 and up, unless a pair with far more samples is affordable. A new kind of term would be a new idea
outcome: unresolved
evidence: own sampling
evaluator: own sampler along the drift with the compiled engine of qmbl-gas-rounds at 63ac82ad (strict double)
artifacts: https://github.com/jjoshua2/open-problems/tree/c0d3bb89058d3d224e233e835230e91aeeeb20d4/research/heg2d-ladder/claude-rounds-69p30
branch: claude-heg2d-refits-20261223
commit: c0d3bb89058d3d224e233e835230e91aeeeb20d4
pr: none
---

**Question.** The rounds liquid lies 1.2 below iterated backflow at 57 electrons and rs 30, and 1.0 at 69 electrons and rs 20. Is it also lower at 69 electrons and rs 30? Energies in uHa per electron.

**Run.** Start: the 57-electron state at rs 30 of X-rounds-liquid-57p30, carried by the scaling rules. 40 curvature-scaled steps with 2,048 walkers, 18 minutes on 4 CPU cores.

| State | Samples | Energy | Evidence |
|---|---:|---:|---|
| rounds liquid | 65,536 | -31956.79 ± 0.18 (halves -31956.66 and -31956.92) | own sampling |
| #444, iterated backflow | 65,536 | -31956.51 ± 0.16 | one accelerated run |

**Decision.** The gate asked for 3 standard errors and this is 1.2, so no full runs and no entry. #444 stays the best state. The two energies come from different samplers and separate samples.

**What it teaches.** The gain of the rounds form over iterated backflow with all spins alike: 57 electrons 22, 9, 2.7 and 1.2 at rs 5, 10, 20 and 30, and 69 electrons 9, 3.6, 1.0 and 0.3 at the same densities. It fades with rs and with size, so expect little from this form at rs 30 and above in cells of this size.
