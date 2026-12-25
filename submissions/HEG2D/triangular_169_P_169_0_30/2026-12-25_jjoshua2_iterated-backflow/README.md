# HEG2D/triangular_169_P_169_0_30: iterated backflow, all spins alike

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) det[phi_k(X)]

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density.
- **phi_k** are the 169 lowest plane waves of the triangular cell, all in closed shells.
- 3,108 parameters, real, zero twist. Every electron has the same spin.

**Training.** The weights came from our states of 69 electrons (square cell) and 91 electrons (triangular cell) at the same density, carried by a scaling rule. Then 8 steps of stochastic reconfiguration with 1,024 walkers and 30 steps with 2,048 walkers in which every direction is scaled by the measured curvature of the energy. That took an hour and a half on 4 CPU cores. The weights are the mean over the last steps. The carried state was already below the listed value before any training on this cell.

## Measurement

**-31925.80 +- 0.08**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains each), combined by its own rule. The runs agree within 0.7 standard errors.

| Run | Sampler | Seed | Samples | Energy | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 101 | 65,536 | -31925.85 +- 0.12 | qualified; R-hat 1.013, tail index 2.64 and a group of chains with higher weight are warnings |
| 2 | one-electron moves (second sampler) | 202 | 65,536 | -31925.75 +- 0.10 | qualified; R-hat 1.013, tail index 2.63 and a group of chains with higher weight are warnings |

Two parts of the verifier were replaced to make the runs fast on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 3e-13 Ha on 8 samples of each run. log|psi| inside the sampler comes from a compiled copy of state.py, compared with it on 64 random configurations. **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

We did not compare these runs with our own sampler, which uses a different move. In training it read about -31925.8 +- 0.4.

The best listed variational value is -31920.77 +- 0.03 (self-attention network, arXiv:2607.08616), 5.0 higher. The fixed-node diffusion value of the same source is -31919.7 +- 0.1.

**Trapped electrons.** After 360 moves of our own sampler, 2 of 2,048 uniform random starts were far off in energy. One is trapped, with log|psi| 650 below the median. The other has an ordinary log|psi|. Of 252 tight clusters, 101 of the tightest had not come apart when the test ended, with log|psi| at least 35 below that of ordinary positions.

## AI involvement

Claude wrote the code, and trained and measured the state. The account owner set the goals.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/98d3c0b12ed430a11fd65b575d33e165c65c5ed6/research/heg2d-tri169-rs30
