---
item: X-pair-motion-114b10-114b20
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-25
system: HEG2D/square_114_P_57_57_10
outcome: helped
evidence: two full runs with the verifier's samplers, gates and statistics (own Laplacian, 8 samples of each run compared with the verifier's); the unmodified scorer was not run
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_10
commit: 28cc3e26
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/56 (update drafted, waiting for M)
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 114 electrons at rs 10, started from our trained 74-electron state at the same density (#439). Energies in µHa per electron.

**Result:** -85534.9 ± 0.5 over two full runs (-85534.1 ± 0.7 and -85535.8 ± 0.8, 1.6 standard errors apart), 177 below #56 (-85357.9 ± 2.7) and 1,305 below the listed value.

| Step | Energy |
|---|---:|
| carried from 74 electrons, no training | about -85525 |
| 37 Newton steps, 4,096 walkers | about -85535 |

**Crowded starts:** 2,048 uniform starts all reach ordinary configurations. 61 of 252 clusters (17 or more electrons at 0.25 or 0.12 of their spacing) stay packed at log|psi| -501 or less, against -393 or more, so they carry no weight.

**The warning about a group of chains:** 4 of 128 chains in each run sit about 1.2 higher in median log|psi|. `modes.py` shows slow mixing: the chain medians of the two halves of a run correlate by only 0.10 and -0.08.

**Checks that failed or were skipped:** Unmodified scorer not run. R-hat of 1.017 and tail indices of 2.5 and 2.3 are warnings.

**Next:** the update of #56 waits for M's yes. rs 30 needs its second run, rs 50 has not started.
