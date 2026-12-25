# 181 electrons, all spins alike, fcc cell, rs 50

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Energies in microhartree per electron.

Start: the plain state of `research/heg3d-fcc/claude-q15-checks/entries/fcc_181_P_181_0_50` (commit f7da9d09), written in the numbers of this one (`train/fromq.py`). Then 40 training steps of 1,024 walkers (`logs/train.log`), 475 numbers.

| | energy |
|---|---:|
| this state, 8,192 fresh samples of our own sampler | -14439.16 ± 0.16 |
| plain state, three runs of 65,536 samples | -14425.40 ± 0.09 |
| listed VMC | -14371.2 ± 0.4 |

128 tight clusters of 4 to 181 electrons all come apart within 2,000 plain moves (`logs/starts181_50.log`). `state.py` and the engine agree to 2e-10 in log psi. The verifier's `evaluate()` has not been run on it, nor `logpsi-check`.

`train/chain181.sh` does the other densities (rs 60, 70, 80, 100, 40, 30), not started. Its paths are those of our machine. `train.py` now saves every 3 steps.
