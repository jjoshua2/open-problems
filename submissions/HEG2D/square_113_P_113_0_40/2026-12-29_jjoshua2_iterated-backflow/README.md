# HEG2D/square_113_P_113_0_40: iterated backflow

**New entry, not an update.** This cell also has our open entry #336, which holds an older state of another form at -0.02441424 +- 0.00000083 Ha per electron. The state here is lower. That entry is not changed.

## The state

    psi = exp(U) det[phi_k(X)]

All electrons have the same spin, so there is one determinant of plane waves.

- **X** are moved coordinates: three stages of backflow. In every stage an electron is moved by its neighbours, with amplitudes from a small network of three-electron features, and the next stage starts from the moved positions.
- **U** holds pair and three-electron terms and the six longest waves of the density. The contact slope of like spins, 1/3, is exact.
- 3,108 parameters, real, zero twist. The same form as our entries [#446](https://github.com/quantum-many-body-leaderboard/open-problems/pull/446) and [#443](https://github.com/quantum-many-body-leaderboard/open-problems/pull/443).

**Training.** The start was our trained state of the same cell at rs 30, carried to this density by scaling rules. Then 15 steps of stochastic reconfiguration with 2,048 walkers and 24 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores. The weights are the mean over the last 12 steps.

## Measurement

-0.02443155 +- 0.00000006 Ha per electron, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, statistics and gate code of our fork's research verifier (research-stable 2.7.1, based on v1.14.3) with our own compiled energy code, on our own machine:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 7531 | 65,536 | -0.02443169 +- 0.00000008 | qualified, R-hat 1.013, tail index 2.5 and a group of chains with higher weight are warnings |
| 2 | one-electron moves (second sampler) | 7532 | 65,536 | -0.02443140 +- 0.00000009 | qualified, R-hat 1.016, tail index 2.5 and a group of chains with higher weight are warnings |

They agree within 2.4 standard errors, and the combination rule of verifier v1.14.3 reports no problems. Their difference is large for two runs of one state, but inside the limit of 2.5 that the verifier sets. The group in the warnings is 7 of 128 chains in run 1 and 6 in run 2, whose median log|psi| is about 1.1 and 1.5 above that of the others. It is slow mixing and not a separate state: the chain medians of the first and the second half of a run don't correlate (-0.05 and -0.06), and the energy of these chains agrees with that of the rest.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own exact Laplacian. It equals the verifier's to 7e-14 Ha on 8 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. The research verifier of our fork (research 2.9.1, `compare-evaluators`) compared that compiled code with the published state on 20 configurations, 16 of them samples of the two runs: log|psi| agrees to 1e-11, the sign everywhere and the kinetic energy to 2e-10 Ha. The compiled code is `engine.cpp` at [c43c0cf5](https://github.com/jjoshua2/open-problems/blob/c43c0cf500b5a6953587616e3f836947b48a5a0b/research/heg2d-ladder/claude-pair-motion/train/engine.cpp). **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

This is 76 microhartree per electron below the best listed variational value, -0.02435550 +- 0.00000200 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 2,048 chains from uniform random positions were run; at each of the last four checks at most 2 stood far from the usual energy. In 252 more chains, a tight cluster of 4 to 113 electrons was the start, squeezed to between 0.6 and 0.12 of its size. 175 dissolved. The other 77 started with 9 or more electrons squeezed to 0.4 or less, and their log|psi| is at most -1808, against at least -1739 in ordinary chains, so they carry no weight. The highest log|psi| in any of the 252 chains was -1702.5, against -1708.6 in 1,024 ordinary configurations.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/25567a2baf8cf4b3261d5a727dfe2138d16f5ffe/research/heg2d-ladder/claude-iterated-polarized/square_113_P_113_0_40
