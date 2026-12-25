---
item: X-pair-motion-74b5-114b5
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-25
system: HEG2D/square_114_P_57_57_5
outcome: helped
evidence: two full runs with the verifier's samplers, gates and statistics (own Laplacian, 8 samples of each run compared with the verifier's); the unmodified scorer was not run
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion
commit: 410514ac
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/97 (update drafted, waiting for M)
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 114 electrons at rs 5, started from our trained 74-electron state at the same density. Energies in µHa per electron.

**Result:** -149912.1 ± 1.4 over two full runs (-149912.8 ± 1.9 and -149911.5 ± 2.0), 459 below #97 (-149453.6 ± 9.7) and 3,062 below the listed value.

| Step | Energy |
|---|---:|
| carried from 74 electrons, no training | about -149890 |
| shared numbers of X-joint-pair-motion-wide, no training | -149813 ± 10 |
| 15 quick steps | about -149900 |
| 60 Newton steps, 4,096 walkers | -149912 (steady from step 20) |

So a trained state of the next smaller cell at the same density is within 0.02% of the energy before any training here, and 20 Newton steps would have been enough.

**Crowded starts:** 2,048 uniform starts all reach ordinary configurations. Of 252 clusters 245 dissolve; 7 with all 114 electrons at an eighth of their spacing stay packed at log|psi| -10371 or less, against -110 or more.

**The warning about a group of chains:** 3 of 128 chains in run 1 and 1 in run 2 sit 1.2 to 1.4 higher in median log|psi|. `modes.py` shows slow mixing: the chain medians of the two halves of a run correlate by only 0.15 and 0.10.

**Trap:** the closing checks of `score_fast.py` evaluate log|psi| in batches of 4,096. At 114 electrons that does not fit in 16 GB and killed the run (and probably restarted the machine). Batches of 256, and 1 for the verifier's own Laplacian, need 5 GB. The changed file is in the folder above.

**Checks that failed or were skipped:** Unmodified scorer not run. Tail index 2.6 and 2.7 are warnings.

**Next:** rs 10 (in its full runs), then rs 30 and 50.
