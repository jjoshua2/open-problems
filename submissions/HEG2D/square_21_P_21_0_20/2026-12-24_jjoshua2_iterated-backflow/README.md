# Iterated backflow on HEG2D/square_21_P_21_0_20

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) det[phi_k(X)]

All electrons have the same spin, so there is one determinant of plane waves.

- **X** are moved coordinates: three stages of backflow. In every stage an electron is moved by its neighbours, with amplitudes from a small network of three-electron features, and the next stage starts from the moved positions.
- **U** holds pair and three-electron terms and the six longest waves of the density.
- This is the form of our 58-electron entries, here for the first time on a cell with all spins alike.
- **Parameters:** 3,108. **Training:** 15 steps of stochastic reconfiguration with 2,048 walkers, then 80 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy (`train/newton.py`). The weights are the mean over the second half of these steps.
- **Provenance:** the start is our 26-electron state with both spins at rs 20, whose weights began as those of our 58-electron state at rs 5 (three-electron features, another Claude session of the same account). A rule carried the functions for equal spins to this cell; the terms for opposite spins were left out. Then it was trained again here.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-46507.7 ± 0.3**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples each), combined by its own rule. The runs agree within 0.75 standard errors.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -46507.5 ± 0.3 | 1.0081 |
| second sampler | 65,536 | -46507.9 ± 0.4 | 1.0112 |

Both runs qualify, both with status `warn`. Gates that warn: R-hat 1.0081 and 1.0112 (warning above 1.01, failure above 1.05); Hill tail index 2.02 and Hill tail index 2.58 for the local energy (a heavy tail from positions next to a zero); thermalisation: Geweke z -0.89, halves z -1.12, MSER cut 0.0% and Geweke z -1.48, halves z -1.31, MSER cut 38.2%.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -46456.4 ± 0.3. Our other open entry for this instance, [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) at -46492.2 ± 3.9, is a different state.

**Our own sampler**, from random starts and with a different move, gives -46507.4 ± 0.3 (65,536 samples, without 358 that lie far outside, from walkers stuck as described below).

With plain moves of all electrons, as in the official sampler, none of 8,192 uniform random starts stays trapped. With our own moves, which follow a drift, 6 of 2,048 stayed in a tight cluster of three electrons, with log|psi| 27 or more below the usual. All 252 tight clusters of 4 to 21 electrons came apart.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
