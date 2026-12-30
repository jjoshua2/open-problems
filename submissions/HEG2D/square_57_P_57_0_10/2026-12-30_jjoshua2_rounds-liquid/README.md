# HEG2D/square_57_P_57_0_10: liquid in three rounds of backflow

**What is new.** A new kind of state for this cell: three rounds of backflow, with two electrons also moving together. It improves on our iterated backflow state in [#410](https://github.com/quantum-many-body-leaderboard/open-problems/pull/410), which stays open.

**State.** psi = exp(U) det[phi_j(X_i)], one determinant, all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together. The determinant D becomes (1 + 1/2 sum over i, j of W_ab(r_ij) d_ia d_jb) D, and each plane wave q of electron i gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.

533 trained numbers.

**Origin.** The form, trainer and compiled engine come from another thread of our project (`qmbl-gas-rounds`), also used in our entry for 21 electrons at rs 5. It took its first numbers from our 37-electron state at rs 10, with the pair function and the joint-motion numbers scaled to the new size. No weights from other groups were used.

**Training.** 40 steps with 2,048 walkers in double precision, each step scaled by the measured curvature of the energy. The final numbers are the average over the second half of the steps.

## Measurement

-0.08464540 +- 0.00000079 Ha per electron, from two accelerated runs at the full budget, one with each of the verifier's samplers (electron-gas code v1.14.2):

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 615208 | 65,536 | -0.08464575 +- 0.00000109 | qualified, warning for heavy tails |
| 2 | one-electron moves (second sampler) | 142997 | 65,536 | -0.08464502 +- 0.00000114 | qualified, warning for heavy tails |

They agree within 0.5 standard errors, and the verifier's combination reports no problems.

**These are accelerated runs.** Two parts of the verifier's code are replaced to make this possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 3e-13 Ha on 32 samples of each run. The sampler's log|psi| comes from a compiled copy of the state, which equals state.py to 1e-9 on 64 ordinary and 64 uniform random configurations, and to 1.8e-5 on 32 with all electrons crammed into a square of side 3 rs. The samplers, burn-in, gates and statistics are the verifier's own. The unchanged program loads the state and returns the same log|psi| on 32 configurations. We did not run its unmodified `score`, and QMBL has not measured this state.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.083900(50) | listed variational value (Tanatar and Ceperley, 1989) |
| -0.0846361(6) | #410, two full accelerated runs |
| **-0.08464540(79)** | this entry, variational |

The new state is 9.3 microhartree per electron below #410, 9.4 combined standard errors.

**Our own sampler**, with moves along the drift, gives -0.08464610 +- 0.00000131 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 57 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go. 242 came apart within 5,120 moves. 10, squeezed to 0.12, were still on their way, with log|psi| between -3,721 and -326, against -174 for ordinary positions, so they carry no weight. The highest log|psi| on the way was 1.9 above the largest of an ordinary sample.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code: https://github.com/jjoshua2/open-problems/tree/36746951159705f7bc83d53de846267683e30bea/qmbl-gas-rounds. Weights and score files: https://github.com/jjoshua2/open-problems/tree/36746951159705f7bc83d53de846267683e30bea/qmbl-gas-rounds/states/HEG2D/square_57_P_57_0_10
