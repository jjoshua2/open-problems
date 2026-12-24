# Iterated backflow on HEG2D/square_69_P_69_0_5

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) det[phi_k(X)]

All electrons have the same spin, so there is one determinant of plane waves.

- **X** are moved coordinates: three stages of backflow. In every stage an electron is moved by its neighbours, with amplitudes from a small network of three-electron features, and the next stage starts from the moved positions.
- **U** holds pair and three-electron terms and the six longest waves of the density.
- This is the form of our 58-electron entries, here with all spins alike.
- **Parameters:** 3,108. **Training:** 15 steps of stochastic reconfiguration with 2,048 walkers, then 50 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy (`train/newton.py`). The weights are the mean over the second half of these steps.
- **Provenance:** Carried from our 57-electron state with all spins alike at the same density.

`state.py` is the whole state. The trainer, the checks and a short account of the physics are in the same folder.

## Measurement

**-144391.3 ± 1.4**: one full run with the first sampler, the gates and the statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler. Our own sampler agrees, see below.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -144391.3 ± 1.4 | 1.0063 |

It qualifies, with status `warn`. Gates that warn: Hill tail index 2.78 for the local energy (a heavy tail from positions next to a zero).

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -143100.0 ± 50.0. Our other open entries for this instance, [#111](https://github.com/quantum-many-body-leaderboard/open-problems/pull/111) at -144236.8 ± 197.4 and [#136](https://github.com/quantum-many-body-leaderboard/open-problems/pull/136) at -144298.2 ± 16.4, are different states.

**Our own sampler**, from random starts and with a different move, gives -144392.2 ± 1.2 (65,536 samples; it limits every energy to within 12 times the median distance from the median, which touches 163 of them).

No electron stays trapped under plain moves of all electrons, as in the official sampler: of 1,024 uniform random starts, all came back to the usual values of log|psi|. With our own faster moves along a drift, 0 of 2,048 random starts were still far off in energy when the test ended. Of 252 tight clusters of 4 to 69 electrons, 28 of the tightest (13 to 69 electrons squeezed to an eighth or a quarter of their distances) had not come apart when the test ended, with log|psi| still 134 or more below that of ordinary positions.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
