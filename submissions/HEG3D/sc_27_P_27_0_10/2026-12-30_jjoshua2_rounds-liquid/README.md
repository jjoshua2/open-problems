# HEG3D/sc_27_P_27_0_10: liquid in three rounds of backflow

**What is new.** Our first state for this cell: three rounds of backflow, with two electrons also moving together.

**State.** psi = exp(U) det[phi_j(X_i)], one determinant, all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together. The determinant D becomes (1 + 1/2 sum over i, j of W_ab(r_ij) d_ia d_jb) D, and each plane wave q of electron i gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.

694 trained numbers.

**Origin.** The form, trainer and compiled engine come from another thread of our project (`qmbl-gas-rounds`), also used in our entry for 21 electrons at rs 5 in two dimensions. It started from theory alone: the pair functions come from an equation for the pair structure of the gas and the joint-motion numbers from the random-phase approximation. All other numbers started at zero. No weights from other groups were used.

**Training.** 50 steps with 2,048 walkers in double precision, each step scaled by the measured curvature of the energy. The final numbers are the average over the second half of the steps.

## Measurement

-0.05261208 +- 0.00000128 Ha per electron, from four accelerated runs at the full budget, two with each of the verifier's samplers (electron-gas code v1.14.2). **The first two runs disagree.**

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 330417 | 65,536 | -0.05261521 +- 0.00000125 | qualified, warning for heavy tails |
| 2 | one-electron moves (second sampler) | 905128 | 65,536 | -0.05260917 +- 0.00000134 | passes every gate |
| 3 | all-electron moves | 556031 | 65,536 | -0.05261152 +- 0.00000123 | passes every gate |
| 4 | one-electron moves (second sampler) | 208447 | 65,536 | -0.05261207 +- 0.00000157 | qualified, warning for heavy tails |

Runs 1 and 2 were our first pair. They differ by 3.3 standard errors, above the verifier's limit of 2.5, so that pair failed. We then fixed one repeat with new seeds and the rule for its use, before seeing any of its energies. Runs 3 and 4 are that repeat. They agree within 0.3 standard errors and pass. The energy is the weighted mean of all four, and its error is widened by a factor of 1.9 for their scatter. The cause of the first disagreement is not known. Rare extreme samples don't explain it.

**These are accelerated runs.** Two parts of the verifier's code are replaced to make this possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 2e-12 Ha on 32 samples of each run. The sampler's log|psi| comes from a compiled copy of the state, which equals state.py to 3e-12 on 64 ordinary configurations, and to 1e-11 on 64 uniform random ones. The samplers, burn-in, gates and statistics are the verifier's own. The unchanged program loads the state and returns the same log|psi| on 32 configurations. We started its unmodified `score` for the repeat and stopped it for lack of time, before it gave an energy. QMBL has not measured this state.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.0526015(2) | listed variational value, message-passing neural network (Pescia et al.) |
| **-0.05261208(128)** | this entry, variational |

The new state is 10.6 microhartree per electron below the listed value, 8.1 combined standard errors with the widened error.

**Our own sampler**, with moves along the drift, gives -0.05261322 +- 0.00000088 from 131,072 samples.

**Crowded configurations.** We squeezed clusters of 4 to 27 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go. All came apart within 1240 moves, and the highest log|psi| on the way was 0.2 above the largest of an ordinary sample.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code: https://github.com/jjoshua2/open-problems/tree/6bfbdec21a6009f56c07bc900df813b285084c4f/qmbl-gas-rounds. Weights and score files: https://github.com/jjoshua2/open-problems/tree/6bfbdec21a6009f56c07bc900df813b285084c4f/qmbl-gas-rounds/states/HEG3D/sc_27_P_27_0_10
