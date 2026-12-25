---
item: X-pair-motion-42b5
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 3
gain: 0.022%
date: 2026-12-24
system: HEG2D square_42_P_21_21_5
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our compiled formula, equal to 5e-14 Ha)
branch: claude-q19-ising-20261223
commit: 9d9104792d0623f31a8d951db961c425102e1a25
pr: 142 (update drafted, waiting for M)
---

**What I tried:** the pair-motion form on 42 electrons at rs 5, from two starts: our 26-electron state at rs 5, and the 42-electron state at rs 10. `train/cell.py` did all steps.

**Result:** µHa per electron.

| State | Energy |
|---|---|
| Listed (patunz) | -149634.99 ± 3.93 |
| #142, live (repeated backflow, momentum-dependent orbitals, pair excitations) | -150803.4 ± 2.8 |
| from 26 electrons, rs 5 | about -150808 in training after 80 Newton steps |
| **from 42 electrons, rs 10** | **-150836.8 ± 2.0** over two full runs (-150836.7 ± 2.8, -150837.0 ± 3.0) |

**At rs 5, start from the same size at a neighbouring density.** The start from 26 electrons at the same density was some 28 higher after the same ten minutes. At rs 50 it was the other way round, because trapped clusters decide there (X-pair-motion-26b50).

**Checks:** both runs qualify; warnings for R-hat (1.010, run 1) and tail index. Our own sampler from random starts gives -150837.1 ± 2.4. No uniform start of 2,048 stays trapped; 14 of 252 tight clusters (32 or 42 electrons at an eighth of their distances) stay packed with log|psi| 540 or more below ordinary positions. The unmodified full score was not run.

**Worth retrying under other conditions?** The energy was nearly flat at the end of training. More Newton steps may give a few µHa.
