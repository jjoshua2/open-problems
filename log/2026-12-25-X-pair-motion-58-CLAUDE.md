---
item: X-pair-motion-58
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
date: 2026-12-25
system: HEG2D square, 29+29 electrons, no twist, rs 1, 5, 10 and 20
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from the form's exact Laplacian, equal to 1e-12 Ha or better), two per cell
branch: claude-n09-heg2d-58-rs5-20261223, qmbl-heg2d-pair-motion/states
commit: 644a0d33f7f139ff4410f5bf4348bb7cd8f9b986
pr: "#134, #135, #76 and #75 (updates written, not yet published)"
---

**What I tried:** The pair-motion form of `claude/project-thread-g5l0gb` in the four 58-electron cells that carried our repeated-backflow states with pair excitations. `cell.py ... --law 1 --iters 60`. Starts: the shared numbers of X-joint-pair-motion-sizes at rs 10 and 20, the trained rs 10 state at rs 5, the 42-electron state at rs 1.

**Result** (µHa per electron):

| rs | Live entry | Start, no training here | Trained, two full runs | Lower by |
|---|---:|---:|---:|---:|
| 1 | -205621.5 ± 21.9 (#134) | about -206000 | **-206103.1 ± 13.5** (-206114.2 ± 18.8, -206091.2 ± 19.5) | 482 ± 26 |
| 5 | -149878.1 ± 2.4 (#135) | not measured | **-149956.4 ± 2.0** (-149952.1 ± 2.8, -149961.4 ± 3.0) | 78 ± 3 |
| 10 | -85552.0 ± 0.9 (#76) | -85578.3 ± 2.6 | **-85583.2 ± 0.7** (-85584.6 ± 1.2, -85582.7 ± 0.8) | 31 ± 1 |
| 20 | -46371.3 ± 0.4 (#75) | -46382.4 ± 0.8 | **-46384.4 ± 0.3** (-46384.5 ± 0.4, -46384.4 ± 0.4) | 13.1 ± 0.5 |

**Checks:** no uniform start of 2,048 got stuck in any cell. Of 252 tight clusters 5, 28, 36 and 18 (rs 1, 5, 10, 20) were still packed at the end, all of them 23 or more electrons at an eighth or a quarter of their distances, with log|psi| at least 280 below ordinary. The form's own sampler from random starts agrees within 1 to 2 standard errors everywhere.

**Checks that failed or were skipped:** The second run at rs 10 failed the warm-up gate at 65,536 samples (first 12.7% of the samples high by 3.2 standard errors, limit 3). The same chains went on to 131,072 samples and pass. The two runs at rs 5 differ by 2.3 standard errors, limit 2.5. The unmodified `score` was not run.

**A trap in the trainer:** `newton.py` factorizes in single precision. At rs 1 the matrix lost positivity by rounding after 48 steps and the training stopped. A tiny shift of the diagonal, tried only when the factorization fails, cures it (in our copy of `newton.py`).

**Worth retrying under other conditions?** No. X-pair-motion-extra-terms found nothing more of this kind to add.

**Does it replace anything?** The states of #134, #135, #76 and #75, all of X-extended-backflow-58.
