# Electrons that move in rounds, with waves of the spin density, on HEG3D/fcc_244_P_183_61_30

Prepared by an AI system (Claude in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -22617.5 ± 0.7, from our own sampling, not from the verifier. The listed variational value is -22536.9 (Azadi and Drummond 2022), so this is 81 lower. Our plain Slater-Jastrow-backflow state on this cell has -22601.0 ± 0.2 (two full runs with the verifier's sampler, gates and statistics).

**State.** The form of our entries on 136 electrons ([#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465) to [#470](https://github.com/quantum-many-body-leaderboard/open-problems/pull/470)): exp(U) times one determinant of plane waves for each spin, at moved coordinates. About 1,780 numbers, the same count at any number of electrons.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours, separate for equal and opposite spins. Products of the sums enter U, and the electron moves along the vectors among them.
- Pair functions of all distances with the exact cusps.
- Waves of the charge density and of the spin density over the whole cell, in U and in the first move.
- Pairs of electrons of opposite spin are lifted from occupied to empty waves, with one law of 12 numbers for the amplitude.

**Nothing was trained on this cell with this form.** The state is our plain state of 244 electrons (183 up, 61 down) at rs 30, written in the numbers of the new form, plus what training of the new form changed at 136 electrons and the same density. Only the averages that the sums are measured from were set on this cell. At rs 50 with 184 electrons, twelve training steps after this gave no lower energy.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `train/` holds the compiled engine. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from 8,192 samples of our own sampler, 512 chains after 100 moves of burn-in from samples close to the state. The numbers were fixed before, all samples count, and none is clipped. The two halves give -22617.4 and -22617.6. The raw output is in `log.txt`.

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. On the same kind of state at 136 electrons and rs 30, its sampler gave -22654.3 ± 0.9 with 4,096 samples, against -22655.0 ± 0.6 from our own. In that short run the physics gates passed, and the gate on R-hat of log psi did not (1.147, with 32 samples per chain).

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations against the compiled engine (largest difference 6e-11).
- Derivatives, gradient and Laplacian of the engine match automatic differentiation of the JAX version in small cells (`train/test_engine.py`).
- Crowded starts: 72 chains began with a tight cluster of 4 to 244 electrons, squeezed to between 0.6 and 0.12 of its distances. After 5120 moves 71 were back among ordinary configurations, and the other one was still loosening at a far lower log psi. The highest log psi that any chain reached was 3.8 above the largest of 256 ordinary configurations, whose spread is 6.5. It was reached with the cluster gone: no electron had more than 1 other within one rs, against up to 3 in ordinary configurations.

## AI involvement

Claude in Claude Code chose the terms, wrote the code, trained the states and measured them. The account owner set the goal and the general direction.
