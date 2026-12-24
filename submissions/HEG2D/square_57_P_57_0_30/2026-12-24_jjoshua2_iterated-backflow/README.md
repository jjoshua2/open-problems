# Iterated backflow on HEG2D/square_57_P_57_0_30

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) det[phi_k(X)]

All electrons have the same spin, so there is one determinant of plane waves.

- **X** are moved coordinates: three stages of backflow. In every stage an electron is moved by its neighbours, with amplitudes from a small network of three-electron features, and the next stage starts from the moved positions.
- **U** holds pair and three-electron terms and the six longest waves of the density.
- This is the form of our 58-electron entries, here with all spins alike.
- **Parameters:** 3,108. **Training:** 15 steps of stochastic reconfiguration with 2,048 walkers, then 50 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy (`train/newton.py`). The weights are the mean over the second half of these steps.
- **Provenance:** Carried from our state of the same size at rs 20, which came from our 21-electron state with all spins alike.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-31946.9 ± 0.1**: two full runs with the sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples each), combined by its own rule. The runs agree within 1.87 standard errors.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -31946.6 ± 0.2 | 1.0104 |
| second sampler | 65,536 | -31947.1 ± 0.2 | 1.0151 |

Both runs qualify, both with status `warn`. Gates that warn: 0.8% of the chains of the first run have a median log|psi| 1.10 above that of the others and 3.1% of the chains of the second run have a median log|psi| 1.13 above that of the others; R-hat 1.0104 and 1.0151 (warning above 1.01, failure above 1.05); Hill tail index 2.56 and Hill tail index 3.10 for the local energy (a heavy tail from positions next to a zero).

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -31825.0 ± 5.0. Our other open entry for this instance, [#133](https://github.com/quantum-many-body-leaderboard/open-problems/pull/133) at -31908.4 ± 2.3, is a different state. Open entry of others: [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) at -31888.2 ± 0.7.

**Our own sampler**, from random starts and with a different move, gives -31947.0 ± 0.1 (65,536 samples).

No electron stays trapped under plain moves of all electrons, as in the official sampler: of 1,024 uniform random starts, all came back to the usual values of log|psi|. With our own faster moves along a drift, 4 of 2,048 random starts were still far off in energy when the test ended. Of 252 tight clusters of 4 to 57 electrons, 86 of the tightest (9 to 57 electrons squeezed to an eighth or a quarter or 0.4 of their distances) had not come apart when the test ended, with log|psi| still 39 or more below that of ordinary positions.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
