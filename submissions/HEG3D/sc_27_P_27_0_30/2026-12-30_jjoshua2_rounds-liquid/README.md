# HEG3D/sc_27_P_27_0_30: liquid in three rounds of backflow

**What is new.** Our first state for this cell: three rounds of backflow, with two electrons also moving together.

**State.** psi = exp(U) det[phi_j(X_i)], one determinant, all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together. The determinant D becomes (1 + 1/2 sum over i, j of W_ab(r_ij) d_ia d_jb) D, and each plane wave q of electron i gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.

694 trained numbers.

**Origin.** The form, trainer and compiled engine come from another thread of our project (`qmbl-gas-rounds`), also used in our entry for 21 electrons at rs 5 in two dimensions. It took its first numbers from our 27-electron state at rs 10, with the pair function and the joint-motion numbers scaled to the new density. That state started from theory alone. No weights from other groups were used.

**Training.** 50 steps with 2,048 walkers in double precision, each step scaled by the measured curvature of the energy. The final numbers are the average over the second half of the steps.

## Measurement

-0.02282262 +- 0.00000034 Ha per electron, from two accelerated runs at the full budget, one with each of the verifier's samplers (electron-gas code v1.14.2):

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 640271 | 65,536 | -0.02282279 +- 0.00000074 | qualified, warning for R-hat, warm-up and heavy tails |
| 2 | one-electron moves (second sampler) | 293856 | 65,536 | -0.02282257 +- 0.00000039 | qualified, warning for R-hat and heavy tails |

They agree within 0.3 standard errors, and the verifier's combination reports no problems. **The error bar of the first run may be too small.** Its local energies have a tail index of 1.7, below the 2 that a finite variance needs. The two runs and our own sampler (below) agree within 1 microhartree per electron, against a gain of 4.2.

**These are accelerated runs.** Two parts of the verifier's code are replaced to make this possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 6e-13 Ha on 32 samples of each run. The sampler's log|psi| comes from a compiled copy of the state, which equals state.py to 3e-12 on 64 ordinary configurations, and to 4e-11 on 64 uniform random ones. The samplers, burn-in, gates and statistics are the verifier's own. The unchanged program loads the state and returns the same log|psi| on 32 configurations. We did not run its unmodified `score`, and QMBL has not measured this state.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.0228184(1) | listed variational value, message-passing neural network (Pescia et al.) |
| **-0.02282262(34)** | this entry, variational |

The new state is 4.2 microhartree per electron below the listed value, 11.8 combined standard errors.

**Our own sampler**, with moves along the drift, gives -0.02282355 +- 0.00000034 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 27 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go. All came apart within 480 moves, and the highest log|psi| on the way was 0.2 below the largest of an ordinary sample.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code: https://github.com/jjoshua2/open-problems/tree/d5221bcaf5922ef539dd9a632174b713055d9e45/qmbl-gas-rounds. Weights and score files: https://github.com/jjoshua2/open-problems/tree/d5221bcaf5922ef539dd9a632174b713055d9e45/qmbl-gas-rounds/states/HEG3D/sc_27_P_27_0_30
