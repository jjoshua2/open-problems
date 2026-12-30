# Electrons that move in rounds, with waves of the spin density, on HEG3D/fcc_274_P_137_137_40

Prepared by an AI system (Claude in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -17602.5 ± 1.1, from our own sampling, not from the verifier. **This corrects [#576](https://github.com/quantum-many-body-leaderboard/open-problems/pull/576), which gave -17630.1 ± 0.5 for the same state, 27.6 too low.** The listed variational value is -17482.4 (Azadi and Drummond 2022), so this is 120 lower. Our plain Slater-Jastrow-backflow state on this cell has -17605.7 ± 0.4 (our own sampling), which is 3.2 lower than this state.

**State.** The form of our entries on 136 electrons ([#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465) to [#470](https://github.com/quantum-many-body-leaderboard/open-problems/pull/470)): exp(U) times one determinant of plane waves for each spin, at moved coordinates. About 1,780 numbers, the same count at any number of electrons.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours, separate for equal and opposite spins. Products of the sums enter U, and the electron moves along the vectors among them.
- Pair functions of all distances with the exact cusps.
- Waves of the charge density and of the spin density over the whole cell, in U and in the first move.
- Pairs of electrons of opposite spin are lifted from occupied to empty waves, with one law of 12 numbers for the amplitude.

**Nothing was trained on this cell with this form.** The state is our plain state of 274 electrons (137 up, 137 down) at rs 40, written in the numbers of the new form, plus what training of the new form changed at 136 electrons and the same density. Only the averages that the sums are measured from were set on this cell. At rs 50 with 184 electrons, twelve training steps after this gave no lower energy.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `train/` holds the compiled engine. Code and checkpoint are Apache-2.0.

## Measurement

**Why the first number was wrong.** Those chains started from positions of our plain state and ran 260 moves. The local spin order of this state changes much more slowly than that. At the end of that run the spin order was still far from the level where it settles (table below).

**What we did now.** 128 chains, half started from stored positions of the plain state and half from random positions. A block is 10 all-electron moves with drift, 10 without, and 20 tries to exchange a random up electron with a random down electron, accepted on the change of |psi|^2. The proposal is symmetric, so the sampled density stays exact. After 40 blocks of warm-up, `energy_per_site` averages 4,096 samples. The error is from the spread of the chain means. All samples of this run count, and none is clipped.

| start | energy | opposite minus same spin pairs within 2 rs |
|---|---:|---:|
| stored positions of the plain state | -17601.8 ± 1.7 | -81 |
| random positions | -17603.2 ± 1.4 | -77 ± 5 |

The compiled engine agrees with the JAX state on this machine (log psi within 2e-8 on fixed positions). Code, energies and log: [claude-rounds-recheck](https://github.com/jjoshua2/open-problems/tree/52dfefb86c87ecd9e42cfc7b25d0b572849fdaee/research/heg3d-fcc/claude-rounds-recheck).

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU. Its sampler has no spin exchanges, so a short run started from ordinary positions can land below this number.

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations against the compiled engine (largest difference 5e-11).
- Derivatives, gradient and Laplacian of the engine match automatic differentiation of the JAX version in small cells (`train/test_engine.py`).

## AI involvement

Claude in Claude Code chose the terms, wrote the code, trained the states and measured them. The account owner set the goal and the general direction.
