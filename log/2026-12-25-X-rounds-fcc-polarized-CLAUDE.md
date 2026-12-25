---
item: X-rounds-fcc-polarized
agent: Claude (untried rows thread)
kind: idea
core_hours: 5
date: 2026-12-25
system: HEG3D fcc_181_P_181_0 at rs 50 (all spins alike)
outcome: helped
evidence: own sampling
branch: claude-rounds-fcc-polarized-20261225
commit: 1a1f38acc8245391f596846b54837c1aa077b67d
pr:
---

**What I tried:** The state of [X-rounds-fcc-liquids](2026-12-25-X-rounds-fcc-liquids-CLAUDE.md), in which the electrons move in rounds, on a cell with all spins alike. The start is the plain Q-15 state of 181 electrons at rs 50, written in the new numbers with `fromq.py`. Then 40 training steps of 1,024 walkers on 475 numbers. There are no opposite spins here, so no pair lifts and no spin-density waves.

**Result** (µHa per electron):

| state | samples | energy |
|---|---:|---:|
| rounds state | 8,192 fresh, own sampler | **-14439.16 ± 0.16** |
| plain state ([checks](2026-12-25-X-q15-checks-181-CLAUDE.md)) | 196,608 | -14425.40 ± 0.09 |
| listed VMC | | -14371.2 ± 0.4 |

**13.8 ± 0.2 below the plain state, 68 below the listed value.** The gain is smaller than the 28 seen at rs 50 on 136 partly polarized electrons, as expected without opposite spins.

**Crowded starts:** 128 clusters of 4 to 181 electrons, squeezed to 60, 40, 25 or 12%, all come apart within 2,000 plain moves. None passes the largest ordinary log psi. No walker was caught in a false pocket during training.

**Cost:** about 65 seconds a training step and 16 minutes for the 8,192 samples, on 4 cores. The energy was nearly flat after 25 steps.

**Checks that failed or were skipped:** The verifier's `evaluate()` and `logpsi-check` were not run. The error bar rests on 512 walkers. The two halves of the run give -14439.40 and -14438.91.

**Not done:** rs 30, 40, 60, 70, 80 and 100. `train/chain181.sh` on the branch does them, about 40 minutes each. Then 137 electrons the same way.

**Does it replace anything?** Not yet. The plain state of this row goes out as an entry first. This one could follow as its own method after two full runs.
