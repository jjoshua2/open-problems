# 181 electrons, all spins alike, fcc cells, rs 30 to 100

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Energies in microhartree per electron. This page covers the seven folders `fcc_181_P_181_0_RS`.

**Start and training.** The plain states of `research/heg3d-fcc/claude-q15-checks/entries` (commit f7da9d09), written in the numbers of this form (`train/fromq.py`), 475 numbers. rs 50 had 40 training steps of 1,024 walkers. Every other density took over what training had changed at its neighbour (`--teach`, from 50 up to 100 and from 50 down to 30) and had 16 steps of its own.

**Energies.** Two runs of our own sampler, 8,192 samples each: one from the walkers of the training (`own2*`, at rs 50 `own181_50`), one from uniform random positions (`own3*`).

| rs | from trained walkers | from random positions | both | plain state | lower by |
|---|---|---|---|---|---|
| 30 | -22525.90 ± 0.36 | -22526.23 ± 0.38 | -22526.07 ± 0.26 | -22510.24 ± 0.19 | 15.8 |
| 40 | -17583.92 ± 0.23 | -17583.87 ± 0.22 | -17583.90 ± 0.16 | -17569.05 ± 0.14 | 14.8 |
| 50 | -14439.16 ± 0.16 | -14438.99 ± 0.16 | -14439.07 ± 0.11 | -14425.40 ± 0.09 | 13.7 |
| 60 | -12260.81 ± 0.12 | -12260.84 ± 0.13 | -12260.82 ± 0.09 | -12248.33 ± 0.11 | 12.5 |
| 70 | -10661.71 ± 0.10 | -10661.93 ± 0.10 | -10661.82 ± 0.11 | -10649.68 ± 0.09 | 12.1 |
| 80 | -9437.01 ± 0.08 | -9436.93 ± 0.08 | -9436.97 ± 0.05 | -9425.54 ± 0.08 | 11.4 |
| 100 | -7682.48 ± 0.06 | -7682.47 ± 0.06 | -7682.48 ± 0.04 | -7672.22 ± 0.06 | 10.3 |

At rs 70 the error of the average is widened by 1.53, the scatter of the two runs.

**Checks.** `op_verify.py logpsi-check` passes for all seven (`logs/logpsi.log`). 128 crowded starts (`logs/starts*`): all come apart at rs 40, 50, 60 and 70. At rs 30, 80 and 100 there are 15, 2 and 4 clusters of 20 to 64 electrons left after 5,120 moves. `train/knots.py` shows that such clusters sit on local maxima of log psi 178 or more below ordinary positions, so they carry no weight. The verifier's `evaluate()` has not been run.

**A run that doesn't count.** `logs/bad50_drift_from_random.*`: moves along the drift from uniform random positions. After 300 moves 135 of 512 walkers had not moved at all for 100 moves, at log psi 324 to 701 below the average, where the drift is huge. The first half of the samples gave -14513, the second half -14439.2. `own.py --random` now makes plain moves until no walker is far below.
