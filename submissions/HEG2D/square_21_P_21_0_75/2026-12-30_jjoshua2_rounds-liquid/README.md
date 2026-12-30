# HEG2D/square_21_P_21_0_75: liquid in three rounds of backflow

**What is new.** A new kind of state for this cell: three rounds of backflow, with two electrons also moving together. It improves on our extended Slater-Jastrow-backflow state in [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16), which QMBL has measured.

**State.** psi = exp(U) det[phi_j(X_i)], one determinant, all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together. The determinant D becomes (1 + 1/2 sum over i, j of W_ab(r_ij) d_ia d_jb) D, and each plane wave q of electron i gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.

518 trained numbers.

**Origin.** The form, trainer and compiled engine come from another thread of our project (`qmbl-gas-rounds`), also used in our entry for 21 electrons at rs 5. It took its first numbers from our new 21-electron state at rs 40, with the pair function and the joint-motion numbers scaled to the new size and density. No weights from other groups were used.

**Training.** 60 steps with 2,048 walkers in double precision, each step scaled by the measured curvature of the energy. The final numbers are the average over the second half of the steps.

## Measurement

-0.01350380 +- 0.00000005 Ha per electron, from two runs of the research verifier (2.9.1, based on QMBL v1.14.3), one with each of its samplers, at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 845120 | 65,536 | -0.01350380 +- 0.00000007 | qualified, warning for R-hat and heavy tails |
| 2 | one-electron moves (second sampler) | 207339 | 65,536 | -0.01350380 +- 0.00000008 | qualified, warning for R-hat, warm-up and heavy tails |

They agree within 0.1 standard errors, and the verifier's combination reports no problems. **The error bar may be too small.** The verifier calls it unreliable in both runs: the local energies have tail indices of 1.7, below the 2 that a finite variance needs. The two runs and our own sampler (below) agree within 0.2 microhartree per electron, against a gain of 7.4.

**How it was measured.** The research verifier is this account's copy of the QMBL verifier, commit c33ce403, run unmodified as `verify.py pair` with four workers for the local energies. It evaluates the packaged `state.py` itself. The two runs use different samplers and different kinetic energy methods (second derivatives, and finite differences of psi). On 256 samples of each run the two methods differ by at most 2e-05 microhartree per electron on average. QMBL has not measured this state.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.0134570(10) | listed variational value (Tanatar and Ceperley, 1989) |
| -0.0134964(3) | #16, measured by QMBL |
| **-0.01350380(5)** | this entry, variational |

The new state is 7.4 microhartree per electron below #16 and 47 below the 1989 value.

**Our own sampler**, with moves along the drift, gives -0.01350367 +- 0.00000007 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 21 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go. Most came apart. 19 that were squeezed to 0.12 still held a tight cluster after 30,720 moves. Their log|psi| was between -152 and -35, against 26 for ordinary positions, so each has less than exp(-120) of an ordinary weight. A chain that started there would stay, but the verifier's chains start from random positions and none got there. The highest log|psi| on the way was 1.8 above the largest of an ordinary sample.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code: https://github.com/jjoshua2/open-problems/tree/3c3cb5b5575f8202af9d9ef60930d1ff5162f7c4/qmbl-gas-rounds. Weights and score files: https://github.com/jjoshua2/open-problems/tree/3c3cb5b5575f8202af9d9ef60930d1ff5162f7c4/qmbl-gas-rounds/states/HEG2D/square_21_P_21_0_75
