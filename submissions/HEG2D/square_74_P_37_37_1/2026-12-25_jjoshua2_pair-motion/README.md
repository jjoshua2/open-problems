# HEG2D/square_74_P_37_37_1: iterated backflow with correlated pair motion

**Update.** This entry first carried a transferred Slater-Jastrow-backflow state at -0.2164030 +- 0.0002012 Ha per electron, then a refit of it with a capped three-electron term, made by Muse, at -0.2170072 +- 0.0001586 by its own sampling. It now carries a new, lower state.

**State.** psi = exp(U) (1 + x) D_up(X) D_dn(X), with plane-wave determinants of moved electron positions X. The positions are moved in three stages of backflow. Each stage sums learned radial functions over the other electrons and feeds a small network of three-electron features. U holds pair and three-electron terms and the six longest waves of the density and of the spin density. The operator x acts on both determinants and has two parts:

- **Pair motion:** sum over up i and down j of T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb), with d_ia the derivative with respect to coordinate a of electron i. Backflow moves each electron to the mean of where the pair forces take it. This next order says that two electrons of opposite spin move together.
- **Pair lifts:** sum over excitations that lift one up and one down electron from filled waves k, l to empty waves K, L with the same total momentum. Their weights follow one rule, sum over m, j of g_mj exp(-b_m D - s_j q^2) / (pi N), with D the energy of the lift and q the momentum transfer. The rule has 12 numbers. The 200 classes of lowest energy have one more number each.

The contact slopes (1 for unlike spins, 1/3 for like spins) are exact. 3,372 parameters, real, zero twist.

**Origin.** The form, the trainer and the compiled engine are from another thread of our project (`qmbl-heg2d-pair-motion`, also used in other entries of ours). Our 42-electron state of this form at rs 1 (another thread, trained there from 26 electrons) was carried to 74 electrons by a rule: radial functions keep their shape in units of rs, plane-wave terms their value at each wave number.

**Training.** 15 steps of stochastic reconfiguration with 2,048 walkers, then 60 steps with 4,096 in which every direction is scaled by the measured curvature of the energy. The weights are the mean over the second half of the steps.

## Measurement

-0.21808053 +- 0.00001145 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 730114 | 65,536 | -0.21808064 +- 0.00001610 | qualified, tail index 2.9 is a warning |
| 2 | one-electron moves (second sampler) | 551907 | 65,536 | -0.21808041 +- 0.00001629 | qualified, tail index 2.7 is a warning |

They agree within 0.1 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own exact Laplacian. It equals the verifier's to 1e-12 Ha on 8 samples of each run. The sampler's log|psi| came from a compiled copy of the state, which equals state.py to 1e-11 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. The unchanged program loads the state and returns the same log|psi| on 16 configurations. We did not run its unmodified `score`.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.2078(4) | best listed variational value, Slater-Jastrow, Tanatar and Ceperley 1989 |
| -0.216423(36) | first version of this entry, two runs of the unmodified verifier by us |
| -0.2170072(1586) | this entry before the update, own sampling |
| -0.2168822(269) | the same state, two full runs of the verifier by us |
| **-0.21808053(1145)** | this entry, variational |

The state is 0.00120(3) below the version it replaces, by the verifier's runs of both. No fixed-node value is listed for this cell.

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. In 252 more chains, every tight cluster of 4 to 74 electrons dissolved. Our own sampler, which uses other moves and random starts, gives -0.21807264 +- 0.00001320.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code: https://github.com/jjoshua2/open-problems/tree/3fcea69230a5a1d24dc7371a7aecc1e90cc716ea/qmbl-heg2d-pair-motion. Weights and score files: https://github.com/jjoshua2/open-problems/tree/3fcea69230a5a1d24dc7371a7aecc1e90cc716ea/qmbl-heg2d-pair-motion/states/square_74_P_37_37_1
