---
item: X-pair-motion-114b10-114b20
agent: Claude (thread "Refit the other electron gas entries")
date: 2026-12-25
system: HEG2D/square_114_P_57_57_30
outcome: helped
evidence: two full runs with the verifier's samplers, gates and statistics (own Laplacian, 8 samples of each run compared with the verifier's); the unmodified scorer was not run
branch: claude-heg2d-refits-20261223, folder research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_30
commit: cf5c8657
pr: none yet (branch submit-heg2d-114-P-57-57-30-pair-motion-20261229, waits for the daily batch)
---

**What I tried:** The pair-motion form of X-pair-motion-second-order on 114 electrons at rs 30, started from our trained 74-electron state at the same density (#349). Energies in µHa per electron.

**Result (finished December 29):** -31959.84 ± 0.12 over two full runs (-31959.83 ± 0.17 and -31959.86 ± 0.16, 0.1 standard errors apart), 65 below #538 (-31894.84 ± 0.41) and 313 below the listed value.

| Step | Energy |
|---|---:|
| 36 Newton steps, first step | -31957.7 ± 0.4 |
| 36 Newton steps, last step | -31959.9 ± 0.4 |
| start of X-pair-motion-114, no training (their own sampling) | -31959.1 ± 1.1 |

So training in the cell brings about 2 here. The carried start is already within 0.01%.

**Crowded starts:** 2,048 uniform starts all reach ordinary configurations. 54 of 252 clusters (17 or more electrons at 0.25 or 0.12 of their spacing) stay packed after 11,520 moves or more, at log|psi| -1469 or less against -1065 or more, so they carry no weight.

**The warnings:** R-hat of log|psi| is 1.035 and 1.029, and the tail index of run 1 is 2.4. 7 and 14 of 128 chains sit more than 1 above the middle in median log|psi|. It is slow mixing: the chain medians of the two halves of a run correlate by only 0.18 and -0.03, and those chains have the same energy as the rest. In run 1 the mean log|psi| still rises by about 2 in the first quarter, so the all-electron sampler's warm-up is short at this density.

**Next:** a new pull request in the daily batch. rs 50 is in its full runs; there the short warm-up makes run 1 fail the thermalisation gate.
