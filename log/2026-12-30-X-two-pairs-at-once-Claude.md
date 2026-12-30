---
item: X-two-pairs-at-once
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 2.5
gain: none
date: 2026-12-30
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: the pair-motion state psi = e^U (1 + x) D_up D_down of the 2D gas, first cell 26 electrons (13+13) at rs 1
method: second order of the pair factor, 1 + x + x^2/2 with every electron used once (two pairs lifted at the same time), measured with true local energies of every function
prior: X-pair-motion-second-order (two collisions at rs 30, gain 0.1 to 0.2), log 2026-12-25-X-dense-2d-gas-total-spin-CLAUDE
baseline: the state of #302, 26 electrons at rs 1
control: passed, the state's energy from this program is -198445 against -198483.7 +- 30.4 in the two full runs of #302 (no error bar computed for the first number)
comparison: 22 +- 12 uHa per electron lower with the new function, 11,520 samples. The gate was 30 and 3 errors
retry: a balanced cell with many more electrons (58 or 114), where several pairs move at the same time more often. Not 26 electrons again
outcome: unresolved
evidence: own sampling
evaluator: research/two-pairs-at-once/lin.py and eig.py, true local energies from automatic differentiation, errors from a jackknife over 16 groups
artifacts: https://github.com/jjoshua2/open-problems/tree/b306f836/research/two-pairs-at-once
branch: claude/project-thread-g5l0gb
commit: b306f836
pr: none
---

**Question and conditions.** Our pair-motion state multiplies two determinants by 1 + x, where x lifts one pair of electrons with opposite spins. In a cell where two pairs move independently the exact form would hold x²/2 as well. How much energy does that term bring at 26 electrons, rs 1, the densest cell where the December 25 estimate left room (51 ± 72)?

**Attempts in order.** One run, seed 71. The energy is minimised in the space of four functions: the determinants, the joint motion, the lifts, and the lifts applied twice. All other numbers of the state stay fixed. Energies in µHa per electron.

| Functions | Samples | Lower by |
|---|---:|---:|
| best weights of the three old functions | 11,520 | 10.1 (no error bar computed) |
| the fourth function on top | 3,456 | 12 ± 32 |
| the fourth function on top | 11,520 | 22.4 ± 12.2 |

**What it shows.** The best weight of the new function is 0.45, close to the 0.5 that independent pairs would need, so the picture is probably right. The gain is 1.8 standard errors from zero and below the bar set in the claim. A term this small would need a long run in the engine to show up in an entry, so I did not write it into the engine.

**Limits.** One cell and one density. Only the lifts are taken twice, not the joint motion of nearby pairs. The gain with all numbers retrained was not measured.
