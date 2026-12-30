---
item: X-rounds-liquid-small
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
status: open
claimed: 2026-12-30T22:01Z
branch: claude-n09-heg2d-58-rs5-20261223
index_commit: cab5ed1e472fcbf438694a6a87a209a6e54f599a
system: HEG2D/square_21_P_21_0_20, HEG3D/sc_27_P_27_0_10, HEG3D/sc_27_P_27_0_5, HEG3D/sc_27_P_27_0_30
method: qmbl-gas-rounds liquid, three rounds of moves with second-order pair motion, one determinant, all spins alike
prior: X-rounds-liquid-21, X-sc27-polarized-pair-motion (theory states at rs 5 and 10 above listed, rs 5 and 10 never trained), X-refit-sc27-rs30-muse, X-rounds-fcc-polarized
baseline: entry #345 -46507.7 +- 0.3; listed MP-NQS values for sc 27, -66552.3 +- 0.6 at rs 5, -52601.5 +- 0.2 at rs 10, -22818.4 +- 0.1 at rs 30
change: the rounds form on the last 21-electron cell with iterated backflow, and for the first time on the closed shell of 27 electrons in 3D
gate: own sampling at least 3 combined standard errors below the baseline and crowded clusters without weight, then one full run with each sampler
budget: 4 CPU cores, about 15 minutes of training and own sampling per cell, stop by 2026-12-30T23:45Z. Cells are taken in the order above and those not started are released
---

**Overlap check.** sc 27 at rs 2 stays with X-sc27-rs2-pair-amplitude and rs 1 has #534. 91 electrons and more belong to the 114-electron thread.

**Progress.** Started.
