# HEG2D/square_37_P_37_0_75: iterated backflow

**New entry, not an update.** This cell also has our open entry #22, which holds an older state of another form at -0.01348036 +- 0.00000031 Ha per electron. The state here is lower. That entry is not changed.

## The state

    psi = exp(U) det[phi_k(X)]

All electrons have the same spin, so there is one determinant of plane waves.

- **X** are moved coordinates: three stages of backflow. In every stage an electron is moved by its neighbours, with amplitudes from a small network of three-electron features, and the next stage starts from the moved positions.
- **U** holds pair and three-electron terms and the six longest waves of the density. The contact slope of like spins, 1/3, is exact.
- 3,108 parameters, real, zero twist. The same form as our entries [#446](https://github.com/quantum-many-body-leaderboard/open-problems/pull/446) and [#443](https://github.com/quantum-many-body-leaderboard/open-problems/pull/443).

**Training.** The start was our trained state of the same 37 electrons at rs 40, with all lengths scaled. Then 15 steps of stochastic reconfiguration with 2,048 walkers and 24 steps with 4,096 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores. The weights are the mean over the last 12 steps.

## Measurement

-0.01349001 +- 0.00000003 Ha per electron, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, statistics and gate code of our fork's research verifier (research 2.9.1, based on QMBL v1.14.3) with our own compiled energy code, on our own machine:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves, warm-up of 6,000 moves in place of at least 2,000 | 7631 | 65,536 | -0.01348997 +- 0.00000005 | qualified, R-hat 1.016 and tail index 2.5 are warnings |
| 2 | one-electron moves (second sampler), warm-up of 222,000 moves in place of 74,000 | 7632 | 65,536 | -0.01349006 +- 0.00000005 | qualified, R-hat 1.016 and tail index 2.6 are warnings |

They agree within 1.3 standard errors, and the combination rule of verifier v1.14.3 reports no problems.

**The verifier's own warm-up.** Two shorter runs of the first sampler (16,384 samples, seeds 7641 and 7642) with it give -0.01349021 +- 0.00000009 and -0.01348985 +- 0.00000011 and show no unsettled start (Geweke z -1.0 and -0.5). They fail the R-hat limit (1.058 and 1.062), which is hard to meet with a quarter of the samples. They are not used for the energy. The second sampler was not tried with its own warm-up.

**Three changes to the verifier's code**, the first two to make this possible on a CPU. The local energy came from our own exact Laplacian. It equals the verifier's to 2e-14 Ha on 32 samples of each run. The samplers' log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. Both runs use a longer warm-up than the verifier's: 6,000 moves in place of at least 2,000 for the first sampler, and 222,000 in place of 74,000 for the second. This was fixed before the runs, because our state of this cell at rs 40 needed it. Everything else in the samplers, gates and statistics is the verifier's own. The research verifier of our fork (research 2.10.0, `compare-evaluators`) compared that compiled code with the published state on 20 configurations, 16 of them samples of the two runs: log|psi| agrees to 2e-10, the sign everywhere and the kinetic energy to 1e-06 Ha. The compiled code is `engine.cpp` at [c43c0cf5](https://github.com/jjoshua2/open-problems/blob/c43c0cf500b5a6953587616e3f836947b48a5a0b/research/heg2d-ladder/claude-pair-motion/train/engine.cpp). **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` loads the published files and passes on 16 configurations.

This is 52 microhartree per electron below the best listed variational value, -0.01343800 +- 0.00000050 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 2,048 chains from uniform random positions were run; at each of the last four checks at most 271 stood far from the usual energy. That test is short, 340 moves. In all four runs above, every chain reached ordinary energies in the warm-up. In 252 more chains, a tight cluster of 4 to 37 electrons was the start, squeezed to between 0.6 and 0.12 of its size. 115 dissolved. The other 137 started with 4 or more electrons squeezed to 0.4 or less, and their log|psi| is at most -590, against at least -559 in ordinary chains, so they carry no weight. The highest log|psi| in any of the 252 chains was -540.0, against -541.3 in 1,024 ordinary configurations.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/b910a873f8f715090b16dd2fab43bc5af91b4b7e/research/heg2d-ladder/claude-iterated-polarized/square_37_P_37_0_75
