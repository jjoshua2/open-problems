# HEG2D/square_113_P_113_0_5: liquid in three rounds of backflow

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) (1 + 1/2 sum_ij W_ab(r_ij) d_ia d_jb) det[phi_k(X_i)]

One determinant of plane waves (filled shells, zero twist, real), all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together: the sum with W in front of the determinant. Each plane wave q of electron i also gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **548 trained numbers.** The form, the trainer and the compiled engine are those of our 37-electron entries (`qmbl-gas-rounds`).
- **Training.** The start was our 57-electron state of this form at the same density. Then 48 steps with 2,048 walkers, in two rounds, each step scaled by the measured curvature of the energy. The weights are the mean over the last two thirds of the second round.

## Measurement

**-143755.2 ± 1.7**: one full run with the first sampler, the gates and the statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler. Our own sampler agrees, see below.

| Run | Sampler | Seed | Samples | Energy | R-hat | Status |
|---|---|---:|---:|---:|---:|---|
| 1 | all-electron moves | 7551 | 65,536 | -143755.2 ± 1.7 | 1.0054 | pass: no gate warns |

Two parts of the verifier were replaced to make this possible on a CPU, and both are checked in the log. The local energy comes from our own exact Laplacian, which equals the verifier's to 1.5e-12 Ha on samples of the run. The sampler's log|psi| comes from a compiled copy of `state.py`, which equals it to 1.0e-08 on 64 configurations. **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -142150. Our other open entry for this instance, [#464](https://github.com/quantum-many-body-leaderboard/open-problems/pull/464) at -143743.6 ± 1.3, is a different state (iterated backflow without the joint motion). This one is 11.6 ± 2.1 lower.

**Our own sampler**, with moves along the drift, started from the walkers of the training, gives -143754.5 ± 2.2 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 113 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go for 5,120 moves. 251 came apart. One, a cluster of 64 electrons, still had a log|psi| far below ordinary values. The highest log|psi| on the way was 0.1 above the largest of an ordinary sample.

## AI involvement

An AI system (Claude) worked out the terms, wrote the code, trained and measured the state, and wrote this text. The account owner set the goals.

Code: https://github.com/jjoshua2/open-problems/tree/f3ed636267b83850e6e64265bdd8c99406597343/qmbl-gas-rounds. Weights and logs: https://github.com/jjoshua2/open-problems/tree/f3ed636267b83850e6e64265bdd8c99406597343/qmbl-gas-rounds/states/HEG2D/square_113_P_113_0_5
