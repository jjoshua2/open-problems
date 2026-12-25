---
item: X-pair-motion-114b10-114b20
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-25
system: HEG2D/square_114_P_57_57_30
outcome: unfinished
evidence: one full run with the verifier's sampler, gates and statistics (own Laplacian, 8 samples compared with the verifier's); the second run is paused; the unmodified scorer was not run
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_30
commit: a46b2419
pr: none (would update https://github.com/quantum-many-body-leaderboard/open-problems/pull/141)
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 114 electrons at rs 30, started from our trained 74-electron state at the same density (#349). Energies in µHa per electron.

**Result so far:** -31959.83 ± 0.17 in one full run (seed 7471, 65,536 samples, no gate failed), 65 below #141 (-31894.8 ± 0.4 in the full verifier runs of Q-04). The second run (seed 7472) is saved in its warm-up, at block 1,080 of 5,199. **Not confirmed until that run agrees.**

| Step | Energy |
|---|---:|
| 36 Newton steps, first step | -31957.7 ± 0.4 |
| 36 Newton steps, last step | -31959.9 ± 0.4 |
| start of X-pair-motion-114, no training (their own sampling) | -31959.1 ± 1.1 |

So training in the cell brings about 2 here. The carried start is already within 0.01%.

**Crowded starts:** 2,048 uniform starts all reach ordinary configurations. 54 of 252 clusters (17 or more electrons at 0.25 or 0.12 of their spacing) stay packed after 11,520 moves or more, at log|psi| -1469 or less against -1065 or more, so they carry no weight.

**The warnings:** R-hat of log|psi| is 1.035 and the tail index 2.4. 7 of 128 chains sit more than 1 above the middle in median log|psi|. It is slow mixing: the chain medians of the two halves of the run correlate by only 0.18, and those chains have the same energy as the rest.

**Next:** finish the second run, then a new text for #141. rs 50 (#158) is not started here; X-pair-motion-114 has a start at -19811.3 ± 0.2 without training, against -19772.4.
