# HEG2D/square_69_P_69_0_10: liquid in three rounds of backflow

**New entry, not an update.** Energies are microhartree per electron. This cell also has our open entry [#441](https://github.com/quantum-many-body-leaderboard/open-problems/pull/441), an iterated-backflow state at -84802.27 ± 0.43. The state here is of another form and lies 3.6 ± 0.7 lower. That entry is not changed.

## The state

    psi = exp(U) (1 + 1/2 sum_ij W_ab(r_ij) d_ia d_jb) det[phi_k(X_i)]        one determinant, all spins are alike

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. In the next order two electrons also move together. That gives the factor with W, and for each plane wave q of electron i a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers set W and S.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.
- 536 trained numbers. The same form as our entry [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) for 37 electrons.

**Training.** The start was our state of the same form for 57 electrons at the same density, carried to this cell by scaling rules. Then 40 steps with 2,048 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores.

## Measurement

**-84805.85 ± 0.57**, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, warm-up, statistics and gate code of our fork's research verifier (research 2.9.1, based on QMBL v1.14.3) with our own compiled code for the state:

| Run | Sampler | Seed | Samples | Energy | Status |
|---|---|---:|---:|---:|---|
| 1 | all-electron moves | 77101 | 65,536 | -84805.94 ± 0.78 | qualified, warnings: tail index 2.79 |
| 2 | one-electron moves (second sampler) | 77102 | 65,536 | -84805.74 ± 0.84 | passes every gate |

They agree within 0.2 standard errors, and the combination rule of verifier v1.14.3 reports no problems. Our own sampler, with moves along the drift, gives -84805.66 ± 0.68 on 65,536 other samples.

**Two parts were replaced** to make the runs possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 5e-13 Ha on samples of each run. The samplers' log|psi| comes from a compiled copy of `state.py`. The research verifier's `compare-evaluators` (research 2.10.0) compared this code with the published state on 20 configurations, 16 of them samples of the two runs: log|psi| agrees to 6e-10, the sign everywhere and the kinetic energy to 7e-10 Ha. **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

This is 686 below the listed variational value, -84120.0 ± 30.0 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 128 samples of run 1 each got a cluster of 4 to 69 electrons squeezed to 0.6 to 0.12 of its size and walked on for 1,900 moves. 119 clusters dissolved. The other 9 have a log|psi| of at most -1928, against -214 ± 3 in ordinary configurations, so they carry no weight.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/2251e7d333f8e2a1eb5769c65d126703d25ffedb/research/heg2d-ladder/claude-rounds-liquid/square_69_P_69_0_10
