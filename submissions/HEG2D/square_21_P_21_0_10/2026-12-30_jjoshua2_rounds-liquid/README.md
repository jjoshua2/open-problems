# HEG2D/square_21_P_21_0_10: liquid in three rounds of backflow

**What is new.** A new kind of state for this cell: three rounds of backflow, with two electrons also moving together. It improves on our refitted Slater-Jastrow-backflow state in [#594](https://github.com/quantum-many-body-leaderboard/open-problems/pull/594) (built by Muse), which stays open.

**State.** psi = exp(U) det[phi_j(X_i)], one determinant, all spins alike.

- **Rounds.** The electrons move from x to X in three rounds. In each round every electron sums short-ranged functions of its neighbours at their present places: scalars, vectors and tensors. It adds a pair function and products of these sums to U. It moves along its vectors, along tensor times vector, and by terms that depend on what each neighbour sees around itself.
- **Joint motion of two electrons.** Backflow is the mean shift of each electron. The next order says that two electrons also move together. The determinant D becomes (1 + 1/2 sum over i, j of W_ab(r_ij) d_ia d_jb) D, and each plane wave q of electron i gets a factor exp(-q.S_i.q / 2), with S_i a sum over the other electrons. 12 numbers.
- **Orbitals.** Plane waves of the filled shells, zero twist, real.

518 trained numbers.

**Origin.** The form, trainer and compiled engine come from another thread of our project (`qmbl-gas-rounds`), also used in our entry for 21 electrons at rs 5. It took its first numbers from our 21-electron state at rs 5, which was trained from a start that theory gives without sampling, with the pair function and the joint-motion numbers scaled to the new size and density. No weights from other groups were used.

**Training.** 60 steps with 2,048 walkers in double precision, each step scaled by the measured curvature of the energy. The final numbers are the average over the second half of the steps.

## Measurement

-0.08544734 +- 0.00000063 Ha per electron, from two runs of the research verifier (2.9.1, based on QMBL v1.14.3), one with each of its samplers, at the full budget:

| Run | Sampler | Seed | Samples | Energy per electron | Status |
|---|---|---|---|---|---|
| 1 | all-electron moves | 771203 | 65,536 | -0.08544810 +- 0.00000086 | qualified, warning for heavy tails |
| 2 | one-electron moves (second sampler) | 418856 | 65,536 | -0.08544646 +- 0.00000093 | qualified, warning for heavy tails |

They agree within 1.3 standard errors, and the verifier's combination reports no problems.

**How it was measured.** The research verifier is this account's copy of the QMBL verifier, commit c33ce403, run unmodified as `verify.py pair` with four workers for the local energies. It evaluates the packaged `state.py` itself. The two runs use different samplers and different kinetic energy methods (second derivatives, and finite differences of psi). On 256 samples of each run the two methods differ by at most 0.0003 microhartree per electron on average. QMBL has not measured this state.

**Compared with other values** (Ha per electron):

| Value | Source |
|---|---|
| -0.0853877(7) | listed variational value, by patunz |
| -0.0854167(37) | #594, two reduced runs |
| **-0.08544734(63)** | this entry, variational |

The new state is 31 microhartree per electron below #594 and 60 below the listed value.

**Our own sampler**, with moves along the drift, gives -0.08544776 +- 0.00000106 from 32,768 samples.

**Crowded configurations.** We squeezed clusters of 4 to 21 electrons to between 0.6 and 0.12 of their distances and let 252 walkers go. All came apart within 560 moves, and the highest log|psi| on the way was 0.1 below the largest of an ordinary sample.

## AI involvement

An AI system designed, trained and measured the state, and wrote this text. A person set the goal and approved the entry.

Code: https://github.com/jjoshua2/open-problems/tree/3c3cb5b5575f8202af9d9ef60930d1ff5162f7c4/qmbl-gas-rounds. Weights and score files: https://github.com/jjoshua2/open-problems/tree/3c3cb5b5575f8202af9d9ef60930d1ff5162f7c4/qmbl-gas-rounds/states/HEG2D/square_21_P_21_0_10
