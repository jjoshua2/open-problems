# HEG2D/square_37_P_37_0_30: liquid in three rounds of backflow

**Update.** This entry gave -0.03196030(134) Ha per electron, from our own sampler, for a capped three-electron Slater-Jastrow-backflow state (built by Muse and Grok Bot on the state of patunz). It now carries a new, lower state.

**State.** psi = exp(U) det[phi_j(X_i)], one determinant, all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together. The determinant D becomes (1 + 1/2 sum over i, j of W_ab(r_ij) d_ia d_jb) D, and each plane wave q of electron i gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.

524 trained numbers.

**Origin.** The form, trainer and compiled engine come from another thread of our project (`qmbl-gas-rounds`), also used in our entry for 21 electrons at rs 5. It took its first numbers from our new 37-electron state at rs 20, with the pair function and the joint-motion numbers scaled to the new density. No weights from other groups were used.

**Training.** 60 steps with 2,048 walkers, each step scaled by the measured curvature of the energy. The final numbers are the average over the second half of the steps.

## Measurement

-0.03198549 +- 0.00000015 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 902347 | 65,536 | -0.03198537 +- 0.00000019 | passes every gate |
| 2 | one-electron moves (second sampler) | 365071 | 65,536 | -0.03198566 +- 0.00000023 | qualified, warning for R-hat and heavy tails |

They agree within 0.9 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code** make this fast on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 8e-14 Ha on 32 samples of each run. The sampler's log|psi| comes from a compiled copy of the state, which equals state.py to 5.5e-11 on 64 configurations. The samplers, burn-in, gates and statistics are the verifier's own. The unchanged program loads the state and returns the same log|psi| on 32 configurations. We did not run its unmodified `score`.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.0319095(3) | listed variational value |
| -0.0319603(13) | this entry before, own sampler |
| **-0.03198549(15)** | this entry, variational |

The new state is 25 microhartree per electron below the one before and 76 below the listed value.

**Our own sampler**, with moves along the drift, gives -0.03198564 +- 0.00000025 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 37 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go. All came apart within 2200 moves, and the highest log|psi| on the way was 0.5 below the largest of an ordinary sample.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code: https://github.com/jjoshua2/open-problems/tree/6be4486a3d43f8183c5f84c673369ae148b80ed3/qmbl-gas-rounds. Weights and score files: https://github.com/jjoshua2/open-problems/tree/6be4486a3d43f8183c5f84c673369ae148b80ed3/qmbl-gas-rounds/states/HEG2D/square_37_P_37_0_30
