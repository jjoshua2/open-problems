# HEG2D/square_37_P_37_0_40: iterated backflow

**New entry, not an update.** This cell also has our open entry #17, which holds an older state of another form at -0.02445297 +- 0.00000029 Ha per electron. The state here is lower. That entry is not changed.

## The state

    psi = exp(U) det[phi_k(X)]

All electrons have the same spin, so there is one determinant of plane waves.

- **X** are moved coordinates: three stages of backflow. In every stage an electron is moved by its neighbours, with amplitudes from a small network of three-electron features, and the next stage starts from the moved positions.
- **U** holds pair and three-electron terms and the six longest waves of the density. The contact slope of like spins, 1/3, is exact.
- 3,108 parameters, real, zero twist. The same form as our entries [#446](https://github.com/quantum-many-body-leaderboard/open-problems/pull/446) and [#443](https://github.com/quantum-many-body-leaderboard/open-problems/pull/443).

**Training.** The start was our trained state of 113 electrons, all spins alike, at the same density, carried to this cell by scaling rules. Then 15 steps of stochastic reconfiguration with 2,048 walkers and 24 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores. The weights are the mean over the last 12 steps.

## Measurement

-0.02446598 +- 0.00000008 Ha per electron, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, statistics and gate code of our fork's research verifier (research 2.9.1, based on QMBL v1.14.3) with our own compiled energy code, on our own machine:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 7621 | 65,536 | -0.02446601 +- 0.00000011 | qualified, R-hat 1.012 and tail index 2.6 are warnings |
| 2 | one-electron moves (second sampler), warm-up of 222,000 moves in place of 74,000 | 7622 | 65,536 | -0.02446594 +- 0.00000012 | qualified, R-hat 1.014 and tail index 2.1 are warnings |

They agree within 0.4 standard errors, and the combination rule of verifier v1.14.3 reports no problems.

**With the verifier's own warm-up, run 2 fails.** The same seed with 74,000 one-electron moves gives -0.02446623 +- 0.00000012, 0.3 microhartree below the run used here, but it misses the thermalisation gate (Geweke z 4.0, limit 3). The first eighth of its samples lies about 1.4 microhartree above the rest. So the leaderboard's own second run may fail this gate for this entry too, at the right energy. That run is in log.txt as run 3 and is not used for the energy.

**Three changes to the verifier's code**, the first two to make this possible on a CPU. The local energy came from our own exact Laplacian. It equals the verifier's to 9e-15 Ha on 32 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 5e-10 on 64 random configurations. Run 2 uses a longer warm-up than the verifier's, 222,000 one-electron moves in place of 74,000. Everything else in the samplers, gates and statistics is the verifier's own. The research verifier of our fork (research 2.10.0, `compare-evaluators`) compared that compiled code with the published state on 20 configurations, 16 of them samples of the two runs: log|psi| agrees to 2e-12, the sign everywhere and the kinetic energy to 6e-09 Ha. The compiled code is `engine.cpp` at [c43c0cf5](https://github.com/jjoshua2/open-problems/blob/c43c0cf500b5a6953587616e3f836947b48a5a0b/research/heg2d-ladder/claude-pair-motion/train/engine.cpp). **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

This is 87 microhartree per electron below the best listed variational value, -0.02437850 +- 0.00000400 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 2,048 chains from uniform random positions were run; at each of the last four checks at most 1 stood far from the usual energy. In 252 more chains, a tight cluster of 4 to 37 electrons was the start, squeezed to between 0.6 and 0.12 of its size. 170 dissolved. The other 82 started with 9 or more electrons squeezed to 0.25 or less, and their log|psi| is at most -400, against at least -317 in ordinary chains, so they carry no weight. The highest log|psi| in any of the 252 chains was -298.3, against -301.4 in 1,024 ordinary configurations.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/20fea5fd5f79b6fb4b5a7ae5325a6d1123219ab3/research/heg2d-ladder/claude-iterated-polarized/square_37_P_37_0_40
