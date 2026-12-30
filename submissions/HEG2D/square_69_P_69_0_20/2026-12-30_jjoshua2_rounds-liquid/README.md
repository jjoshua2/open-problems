# HEG2D/square_69_P_69_0_20: liquid in three rounds of backflow

**New entry, not an update.** Energies are microhartree per electron. This cell also has our open entry [#443](https://github.com/quantum-many-body-leaderboard/open-problems/pull/443), an iterated-backflow state at -46301.06 ± 0.24. The state here is of another form and lies 1.0 ± 0.3 lower. That entry is not changed.

## The state

    psi = exp(U) (1 + 1/2 sum_ij W_ab(r_ij) d_ia d_jb) det[phi_k(X_i)]        one determinant, all spins are alike

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. In the next order two electrons also move together. That gives the factor with W, and for each plane wave q of electron i a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers set W and S.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.
- 536 trained numbers. The same form as our entry [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) for 37 electrons.

**Training.** The start was our state of the same form for 57 electrons at the same density, carried to this cell by scaling rules. Then 40 steps with 2,048 walkers in which every direction is scaled by the measured curvature of the energy, on 4 CPU cores.

## Measurement

**-46302.02 ± 0.21**, from two accelerated runs at the full budget, one with each of the verifier's two samplers. They use the sampler, warm-up, statistics and gate code of our fork's research verifier (research 2.9.1, based on QMBL v1.14.3) with our own compiled code for the state:

| Run | Sampler | Seed | Samples | Energy | Status |
|---|---|---:|---:|---:|---|
| 1 | all-electron moves | 77201 | 65,536 | -46301.81 ± 0.28 | passes every gate |
| 2 | one-electron moves (second sampler) | 77202 | 65,536 | -46302.28 ± 0.31 | qualified, warnings: R-hat 1.0106 |

They agree within 1.1 standard errors, and the combination rule of verifier v1.14.3 reports no problems. Our own sampler, with moves along the drift, gives -46302.28 ± 0.26 on 65,536 other samples.

**Two parts were replaced** to make the runs possible on a CPU. The local energy comes from our own exact Laplacian, which equals the verifier's to 2e-13 Ha on samples of each run. The samplers' log|psi| comes from a compiled copy of `state.py`. The research verifier's `compare-evaluators` (research 2.10.0) compared this code with the published state on 20 configurations, 16 of them samples of the two runs: log|psi| agrees to 7e-11, the sign everywhere and the kinetic energy to 4e-11 Ha. **These are not runs of the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

This is 217 below the listed variational value, -46085.0 ± 5.0 (B. Tanatar & D. M. Ceperley, 1989).

**Crowded configurations.** 128 samples of run 1 each got a cluster of 4 to 69 electrons squeezed to 0.6 to 0.12 of its size and walked on for 1,950 moves. 116 clusters dissolved. The other 12 have a log|psi| of at most -346, against -272 ± 3 in ordinary configurations, so they carry no weight.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code, weights and both score files: https://github.com/jjoshua2/open-problems/tree/9a75640b5b968353ea320f5f884081a178371509/research/heg2d-ladder/claude-rounds-liquid/square_69_P_69_0_20
