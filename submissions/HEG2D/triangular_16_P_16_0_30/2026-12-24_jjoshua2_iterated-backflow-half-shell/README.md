# HEG2D/triangular_16_P_16_0_30: iterated backflow with a half-filled shell

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) Re det[phi_k(X)]

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density.
- **Waves:** 13 of the 16 electrons fill the first three shells of the triangular cell. The fourth shell has six waves, and three of them, at 120 degrees to each other, take the other three electrons. Their sum is zero, so the total momentum is zero.
- **Real part:** the three opposite waves would do as well. The real part of the determinant is the even sum of the two choices. In the code it is a sum of four real determinants. The odd combination, trained the same way, ends 127 higher, at -31895.
- 3,108 parameters, real, zero twist. Every electron has the same spin.

**Training.** The weights came from our state of 91 electrons in the triangular cell at the same density, carried by a scaling rule. Then 60 steps of stochastic reconfiguration with 2,048 walkers and 80 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy. That takes about five minutes on 4 CPU cores. The weights are the mean over the last 40 steps.

## Measurement

**-32021.87 +- 0.31**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains each), combined by its own rule. The runs agree within 0.4 standard errors.

| Run | Sampler | Seed | Samples | Energy | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 101 | 65,536 | -32021.99 +- 0.46 | qualified; R-hat 1.018 and tail index 2.25 are warnings |
| 2 | one-electron moves (second sampler) | 202 | 65,536 | -32021.76 +- 0.43 | qualified; R-hat 1.017 and tail index 1.95 (below 2, so the verifier calls the error bar unreliable) are warnings |

Two parts of the verifier were replaced to make the runs fast on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 5e-15 Ha on 64 samples of each run. log|psi| inside the sampler comes from a compiled copy of state.py, compared with it on 64 random configurations. **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

Our own sampler, with a different move and random starts, gives -32021.37 +- 0.25.

The best listed variational value is -31990.69 +- 0.003 (Fermi Sets, 50,000 parameters, arXiv:2607.25872), 31.2 higher. The fixed-phase diffusion value of the same source, -31996.36 +- 0.07, also lies above this state. It is bound to the phase of its own network.

**Trapped electrons.** With all-electron moves like those of the verifier, none of 4,096 uniform random starts stays trapped, and 7 of 1,024 tight clusters do. With our own moves, which follow a drift, 2 of 2,048 random starts stay trapped, with log|psi| at least 38 below ordinary positions. Of 252 tight clusters, 127 of the tightest had not come apart when the test ended, with log|psi| at least 35 below that of ordinary positions.

## AI involvement

Claude wrote the code, and trained and measured the state. The account owner set the goals.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/2007ff3558b4b483a0e4f065abaca87f59c152f2/research/heg2d-tri16-rs30
