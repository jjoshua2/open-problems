# HEG2D/square_58_P_29_29_1: iterated backflow with correlated pair motion

**Update.** This entry last carried our repeated-backflow state with pair excitations at -0.20562147 +- 0.00002192 Ha per electron. It now carries a new, lower state.

**State.** psi = exp(U) (1 + x) D_up(X) D_dn(X), with plane-wave determinants of moved electron positions X. The positions are moved in three stages of backflow. Each stage sums learned radial functions over the other electrons and feeds a small network of three-electron features. U holds pair and three-electron terms and the six longest waves of the density and of the spin density. The operator x acts on both determinants and has two parts:

- **Pair motion:** sum over up i and down j of T_ab(r_ij) d_ia d_jb + S_ab(r_ij) (d_ia d_ib + d_ja d_jb), with d_ia the derivative with respect to coordinate a of electron i. Backflow moves each electron to the mean of where the pair forces take it. This next order says that two electrons of opposite spin move together.
- **Pair lifts:** sum over excitations that lift one up and one down electron from filled waves k, l to empty waves K, L with the same total momentum. Their weights follow one rule, sum over m, j of g_mj exp(-b_m D - s_j q^2) / (pi N), with D the energy of the lift and q the momentum transfer. The rule has 12 numbers. The 200 classes of lowest energy have one more number each.

The contact slopes (1 for unlike spins, 1/3 for like spins) are exact. 3,372 parameters, real, zero twist.

**Origin.** The form, the trainer and the compiled engine are from another thread of our project (`qmbl-heg2d-pair-motion`, also used in other entries of ours). The start is our 42-electron state of this form at rs 1, carried to 58 electrons by a rule: radial functions keep their shape in units of rs, plane-wave terms their value at each wave number. Pair excitations are also in entry [#210](https://github.com/quantum-many-body-leaderboard/open-problems/pull/210) for this cell by O. Spjeldnas, which we credited in the version before.

**Training.** 15 steps of stochastic reconfiguration with 2,048 walkers, then 60 steps with 4,096 in which every direction is scaled by the measured curvature of the energy. The weights are the mean over the second half of the steps.

## Measurement

-0.20610312 +- 0.00001355 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 377610 | 65,536 | -0.20611418 +- 0.00001881 | qualified, tail index 2.9 is a warning |
| 2 | one-electron moves (second sampler) | 129384 | 65,536 | -0.20609120 +- 0.00001953 | pass on every gate |

They agree within 0.8 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code**, to make this possible on a CPU. The local energy came from our own exact Laplacian. It equals the verifier's to 5e-13 Ha on 12 samples of each run. The sampler's log|psi| came from a compiled copy of the state, which equals state.py to 7e-13 on 64 random configurations. The samplers, burn-in, gates and statistics are the verifier's own. The unchanged program loads the state and returns the same log|psi| on 16 configurations. We did not run its unmodified `score`.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.20145(25) | best listed variational value, with backflow, Kwon, Ceperley and Martin 1993 |
| -0.20435(10) | fixed-node diffusion with backflow nodes, same paper |
| -0.20460(30) | fixed-node diffusion with plane-wave nodes, Tanatar and Ceperley 1989 |
| -0.205367(28) | open entry #210, variational, as stated there |
| -0.20562147(2192) | this entry before the update |
| **-0.20610312(1355)** | this entry, variational |

The state is below every listed value, the fixed-node ones included, 0.00048(3) below the version it replaces and 0.00074(3) below #210.

**Crowded configurations.** 2,048 chains from uniform random positions all reached ordinary configurations. In 252 more chains, every tight cluster of 4 to 58 electrons dissolved, except 5 in which 45 or more electrons were squeezed to an eighth of their size. Those were still loosening at the end, with a log|psi| more than 350 below ordinary, so they carry no weight. Our own sampler, which uses other moves and random starts, gives -0.20608718 +- 0.00001697.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code: https://github.com/jjoshua2/open-problems/tree/644a0d33f7f139ff4410f5bf4348bb7cd8f9b986/qmbl-heg2d-pair-motion. Weights and score files: https://github.com/jjoshua2/open-problems/tree/644a0d33f7f139ff4410f5bf4348bb7cd8f9b986/qmbl-heg2d-pair-motion/states/square_58_P_29_29_1
