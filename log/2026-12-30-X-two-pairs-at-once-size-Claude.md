---
item: X-two-pairs-at-once
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 2
gain: none
date: 2026-12-30
index_commit: 8b3281f47eef9d57b4794f0b2262993696e3ece1
system: the pair-motion state psi = e^U (1 + x) D_up D_down of the 2D gas, first cell 26 electrons (13+13) at rs 1
method: second order of the pair factor, 1 + x + x^2/2 with every electron used once (two pairs lifted at the same time), measured with true local energies of every function
prior: log 2026-12-30-X-two-pairs-at-once-Claude (26 electrons, rs 1, 22 +- 12), X-spin0-projection-dense
baseline: the states behind our entries at 26 and 42 electrons, rs 10, before the spin-0 part is taken
control: passed for 26 electrons, the energies of the state from this program are -85734.0 and -85735.9 against -85737.8 +- 1.2 in its full run (no error bars computed for the first two)
comparison: at 26 electrons 13.7 +- 2.4 and 11.1 +- 2.4 uHa per electron lower (two seeds), 5.2 +- 1.5 once the spin-0 part is among the functions. 42 electrons 1.9 +- 1.2
retry: only where several pairs move at once and the spin-0 part is already used, for example 114 electrons at rs 10 or below
outcome: failed
evidence: own sampling
evaluator: research/two-pairs-at-once/linx.py, eig.py and five.py, true local energies, errors from a jackknife over 16 groups
artifacts: https://github.com/jjoshua2/open-problems/tree/c5ccac7b/research/two-pairs-at-once
branch: claude/project-thread-g5l0gb
commit: c5ccac7b
pr: none
---

**Question and conditions.** If 1 + x fails because only one pair event fits into the whole cell, the gain of applying the lifts twice should grow with the size. I compared 26 and 42 electrons at rs 10, where the noise is far smaller than at rs 1.

**Attempts in order.** Energies in µHa per electron, below the best weights of the older functions.

| Cell and functions | Samples | Lower by |
|---|---:|---:|
| 26 electrons, seed 82 | 1,536 | 13.7 ± 2.4 |
| 42 electrons, seed 81 | 576 | 0.6 ± 1.6 |
| 42 electrons, more samples of the same run | 1,344 | 1.9 ± 1.2 |
| 26 electrons, seed 83 | 3,648 | 11.1 ± 2.4 |
| the same samples, spin-0 part psi0 = (1 - S²/6) psi among the functions | 3,648 | 5.2 ± 1.5 |
| the same samples, added to psi and psi0 only, free weights | 3,648 | 4.5 ± 2.0 |

On the same samples psi0 alone lies 19.3 ± 6.5 below psi (long run, 15 ± 1).

**What it shows.** The gain does not grow from 26 to 42 electrons. More than half of it at 26 electrons is shared with the spin-0 part, which our entries at rs 10 already use. What is left, 4 to 5, is about the error bar of an entry there and would need a second-order term in the engine, so I did not build it.

**Limits.** 42 electrons were not measured together with the spin-0 part. Two sizes only, both closed shells, so shell effects can hide a slow growth. 114 electrons were not tested. The runs were stopped by me to free the machine, not at a preset number of samples.
