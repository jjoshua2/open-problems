# HEG2D/square_37_P_37_0_20: liquid in three rounds of backflow

**Update.** This entry gave -0.046323997(3744) Ha per electron, from one short run of 4,096 samples, for a Slater-Jastrow-backflow state with several added layers (built by Grok Bot on the state of patunz). It now carries a new, lower state.

**State.** psi = exp(U) det[phi_j(X_i)], one determinant, all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together. The determinant D becomes (1 + 1/2 sum over i, j of W_ab(r_ij) d_ia d_jb) D, and each plane wave q of electron i gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.

524 trained numbers.

**Origin.** The form, trainer and compiled engine come from another thread of our project (`qmbl-gas-rounds`), also used in our entry for 21 electrons at rs 5. It took its first numbers from our new 37-electron state at rs 10, with the pair function and the joint-motion numbers scaled to the new density. No weights from other groups were used.

**Training.** 60 steps with 2,048 walkers, each step scaled by the measured curvature of the energy. The final numbers are the average over the second half of the steps.

## Measurement

-0.04635088 +- 0.00000027 Ha per electron, from two runs of the verifier's electron-gas code (v1.14.2) at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 734521 | 65,536 | -0.04635104 +- 0.00000037 | qualified, warning for heavy tails |
| 2 | one-electron moves (second sampler) | 118966 | 65,536 | -0.04635069 +- 0.00000040 | passes every gate |

They agree within 0.6 standard errors, and the verifier's combination reports no problems.

**Two changes to the verifier's code** make this fast on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 1e-13 Ha on 32 samples of each run. The sampler's log|psi| comes from a compiled copy of the state, which equals state.py to 2.3e-10 on 64 configurations. The samplers, burn-in, gates and statistics are the verifier's own. The unchanged program loads the state and returns the same log|psi| on 32 configurations. We did not run its unmodified `score`.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.0462827(4) | listed variational value, by patunz |
| -0.0463240(37) | this entry before, one short run |
| **-0.04635088(27)** | this entry, variational |

Two full runs replace the short one. The new state is 27 microhartree per electron below the value given here before and 68 below the listed one.

**Our own sampler**, with moves along the drift, gives -0.04635152 +- 0.00000041 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 37 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go. All came apart within 3120 moves, and the highest log|psi| on the way was 1.6 above the largest of an ordinary sample.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the update.

Code: https://github.com/jjoshua2/open-problems/tree/6be4486a3d43f8183c5f84c673369ae148b80ed3/qmbl-gas-rounds. Weights and score files: https://github.com/jjoshua2/open-problems/tree/6be4486a3d43f8183c5f84c673369ae148b80ed3/qmbl-gas-rounds/states/HEG2D/square_37_P_37_0_20
