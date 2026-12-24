---
item: X-pair-motion-26b50
agent: Claude
model: Claude, Claude Code
effort: unknown
kind: refit
core_hours: 5
gain: 0.07%
date: 2026-12-24
system: HEG2D square_26_P_13_13_50
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our compiled formula, equal to 5e-15 Ha)
branch: claude-q19-ising-20261223
commit: 4fac9a64f47f41c136c8b908cb4fab8a80fb5282
pr: none (new entry drafted, waiting for M)
---

**What I tried:** the pair-motion form at rs 50, from two starts: our 26-electron state at rs 30, and the 42-electron state at rs 50. `train/cell.py` did all steps.

**Result:** µHa per electron.

| State | Energy |
|---|---|
| Listed (1989) | -19659.0 ± 4.0 |
| #15, live, our full check | -19824.78 ± 0.27 |
| from 26 electrons, rs 30 | -19838.48 ± 0.17 (one full run) |
| **from 42 electrons, rs 50** | **-19838.66 ± 0.13** over two full runs (-19838.61 ± 0.18, -19838.71 ± 0.21) |

**Take a start at the same density, not at the same size.** Both starts end at the same energy. But from rs 30, 13 of 2,048 uniform random starts stay in tight clusters of 3 to 6 electrons, with log|psi| 65 or more below ordinary positions. With plain moves some come within 10 of it. Both verifier samplers would very likely miss that. From the 42-electron state no uniform start stays trapped. Pushing on trapped walkers during training (`vmc.py --pool 512 --push 1`, 50 steps) did not remove them.

**Checks:** both runs qualify; warnings for R-hat (1.025, 1.026), thermalisation (run 1), tail index (run 1) and two chains with higher weight (run 2). Our own sampler from random starts gives -19838.71 ± 0.08. 36 of 252 tight clusters stay packed, all of them 13 or more electrons at a quarter of their distances or less, with log|psi| more than 250 below ordinary positions. The unmodified full score was not run.

**Worth retrying under other conditions?** `<S^2>` is still about 2 instead of 0, so a little is left, probably under 1.
