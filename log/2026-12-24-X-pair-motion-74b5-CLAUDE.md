---
item: X-pair-motion-74b5-114b5
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-25
system: HEG2D/square_74_P_37_37_5
outcome: helped
evidence: two full runs with the verifier's samplers, gates and statistics (own Laplacian, 8 samples of each run compared with the verifier's); the unmodified scorer was not run
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion
commit: c43c0cf5
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/92 (update not used: #437 holds the same form at the same energy)
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 74 electrons at rs 5, from two starts. Energies in µHa per electron.

**Result:** -150245.8 ± 1.6 over two full runs (-150245.4 ± 2.3 and -150246.1 ± 2.3), 134 below #92 (-150111.6 ± 2.5). The thread "Map electron gas phases and spins" reached -150244.5 ± 2.3 from another start. Two independent trainings that agree within 1.3 ± 2.8 say that this is about where the form ends.

| Start | First energy | After 15 quick steps | After the Newton steps |
|---|---:|---:|---:|
| the 26-electron state at rs 5, carried by `train/carry.py` | -149114 ± 43 | -149896 ± 12 | -150020 ± 10 (18 steps, then dropped) |
| our trained repeated-backflow state of this cell (#92) with the carried pair terms added at one fifth of their size | -150110 ± 12 | -150183 ± 9 | -150242 (steady from step 25 of 80) |

Our extended state (shell factors and pair excitations, X-extended-backflow-sizes) gives about -150200 ± 5 in one full sampling, so the pair-motion form is some 45 lower.

**Recipe:** if a cell already has a trained state of N-09's form, keep it and add the pair terms small. `mix.py` does it; the pair terms at 0.6 of their size cost 1,000 at the start, because the trained backflow already holds part of what they do. At 0.3 the start is as good as without them.

**Carrying to a larger cell:** `factor.py` measures the median of the factor 1 + x in the source and sets it to the same value in the new cell. For 74 to 114 electrons at rs 5 the estimate of `carry.py` was already close (0.108 against 0.081), and the carried state gives about -149890 with no training, against -149813 ± 10 from the shared numbers and -149453.6 ± 9.7 for #97.

**Crowded starts:** 2,048 uniform starts and 252 clusters pass. Seven chains with all 74 electrons at an eighth of their spacing stay packed at log|psi| -5234 or less, against -35 or more.

**Checks that failed or were skipped:** Unmodified scorer not run. Tail index 2.5 and 2.7 are warnings.

**Next:** 114 electrons at rs 5.
