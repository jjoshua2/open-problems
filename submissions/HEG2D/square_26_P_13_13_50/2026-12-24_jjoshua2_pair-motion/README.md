# HEG2D/square_26_P_13_13_50: iterated backflow with correlated pair motion

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) (1 + x) det_up[phi_k(X)] det_dn[phi_k(X)]

    x   = sum over i up, j down of  T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb)
        + sum over (k, l) -> (K, L) of  c(k,l,K,L) (wave k of the up determinant replaced by K, wave l of the down determinant by L)

x is an operator acting on the two determinants, divided by them; d_ia is the derivative with respect to coordinate a of electron i.

- **X** are moved coordinates: three stages of backflow, with amplitudes from a small network of three-electron features. **U** holds pair and three-electron terms and the six longest waves of the density and of the spin density.
- **First sum:** two electrons of opposite spin move together. T couples their momenta along the line between them, S widens each one's position.
- **Second sum:** pairs of opposite spin lifted from occupied waves just below the Fermi surface to empty ones just above it, with the same total momentum, in 102 classes.
- No product of an up and a down determinant can hold either sum.
- 3,280 parameters, real, zero twist. The same form as our 26-electron states at rs 5 to 30 and our 42-electron state at rs 50.

**Training.** The weights of our 42-electron state at rs 50 were carried to 26 electrons by a rule. Then 15 steps of stochastic reconfiguration with 2,048 walkers and 80 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy. That took five minutes on 4 CPU cores. The weights are the mean over the last 40 steps.

## Measurement

**-19838.66 +- 0.13**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples each), combined by its own rule. The runs agree within 0.4 standard errors.

| Run | Sampler | Seed | Energy | Status |
|---|---|---|---|---|
| 1 | all-electron moves | 101 | -19838.61 +- 0.18 | qualified; R-hat 1.025, thermalisation and tail index 2.9 are warnings |
| 2 | one-electron moves (second sampler) | 202 | -19838.71 +- 0.21 | qualified; R-hat 1.026 and a group of chains with higher weight (2 of 128) are warnings |

Two parts of the verifier were replaced to make the runs fast on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 5e-15 Ha on 64 samples of each run. log|psi| inside the sampler comes from a compiled copy of state.py, compared with it on 64 random configurations. **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

Our own sampler, with a different move and random starts, gives -19838.71 +- 0.08 (65,536 samples).

A second training from another start, our 26-electron state at rs 30, ends at the same energy: -19838.48 +- 0.17 in one full run.

The listed variational value is -19659.0 +- 4.0 (Tanatar and Ceperley, 1989). Our other open entry for this instance, [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) at -19825.1 +- 1.4, is a different state.

**Trapped electrons.** 2,048 uniform random starts all reached the usual energies. Of 252 tight clusters of 4 to 26 electrons, 45 of the tightest (13 to 26 electrons squeezed to an eighth or a quarter of their distances) had not come apart when the test ended, with log|psi| at least 200 below that of ordinary positions.

**Total spin.** `<S^2>`, 0 in a singlet, is still about 2. The spin waves of this cell cost very little energy.

## AI involvement

Claude wrote the code, and trained and measured the state. The account owner set the goals.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/4fac9a64f47f41c136c8b908cb4fab8a80fb5282/research/heg2d-26-rs50
