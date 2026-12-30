# HEG2D/square_113_P_113_0_10: liquid in three rounds of backflow

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi = exp(U) (1 + 1/2 sum_ij W_ab(r_ij) d_ia d_jb) det[phi_k(X_i)]

One determinant of plane waves (filled shells, zero twist, real), all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together: the sum with W in front of the determinant. Each plane wave q of electron i also gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **548 trained numbers.** The form, the trainer and the compiled engine are those of our 37-electron entries (`qmbl-gas-rounds`).
- **Training.** The start was our 57-electron state of this form at the same density. Then 48 steps with 2,048 walkers, in two rounds, each step scaled by the measured curvature of the energy. The weights are the mean over the last two thirds of the second round.

## Measurement

**-84615.5 ± 0.7**: one full run with the first sampler, the gates and the statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler. Our own sampler agrees, see below.

| Run | Sampler | Seed | Samples | Energy | R-hat | Status |
|---|---|---:|---:|---:|---:|---|
| 1 | all-electron moves | 7553 | 65,536 | -84615.5 ± 0.7 | 1.0073 | warn: modes: high-log psi chains 0.008 at +1.37, weight 0.12 |

**The warning** concerns one of the 128 chains, whose median log|psi| lies 1.37 above the others. It started 2.2 above them and was back among them in the last quarter of the run. Its energy is ordinary (0.5 standard deviations of the chain means above the mean), and leaving it out changes the energy by 0.03.

Two parts of the verifier were replaced to make this possible on a CPU, and both are checked in the log. The local energy comes from our own exact Laplacian, which equals the verifier's to 5.6e-13 Ha on samples of the run. The sampler's log|psi| comes from a compiled copy of `state.py`, which equals it to 1.5e-09 on 64 configurations. **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -83965. Our other open entry for this instance, [#446](https://github.com/quantum-many-body-leaderboard/open-problems/pull/446) at -84611.5 ± 0.5, is a different state (iterated backflow without the joint motion). This one is 4.0 ± 0.8 lower.

**Our own sampler**, with moves along the drift, started from the walkers of the training, gives -84615.4 ± 0.9 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 113 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go for 5,120 moves. 238 came apart. The other 14 were clusters of up to 64 electrons and still had a log|psi| far below ordinary values. The highest log|psi| on the way was 2.9 above the largest of an ordinary sample.

## AI involvement

An AI system (Claude) worked out the terms, wrote the code, trained and measured the state, and wrote this text. The account owner set the goals.

Code: https://github.com/jjoshua2/open-problems/tree/33d8d3c323caa953e094c2b8606010b508520cce/qmbl-gas-rounds. Weights and logs: https://github.com/jjoshua2/open-problems/tree/33d8d3c323caa953e094c2b8606010b508520cce/qmbl-gas-rounds/states/HEG2D/square_113_P_113_0_10
