# Electrons that move in rounds, all spins alike, on HEG3D/fcc_169_P_169_0_50

Prepared by an AI system (Claude in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -14448.27 ± 0.15, from our own sampling, not from the verifier. The listed variational value is -14379.3, so this is 69 lower. Our simpler state on this cell, [#543](https://github.com/quantum-many-body-leaderboard/open-problems/pull/543), has -14435.04 ± 0.37 from full accelerated runs. This one is 13.2 lower. It is a separate entry, and #543 stays open.

**State.** exp(U) times one determinant of plane waves, at moved coordinates. 475 trained numbers.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours (scalars, vectors and tensors). Products of the sums enter U, and the electron moves along the vectors among them.
- Pair functions of all distances with the exact cusp.
- Waves of the charge density over the whole cell, in U and in the first move.

It is the form of our state on 181 electrons with all spins alike, and of our entries on 136 electrons ([#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465) to [#470](https://github.com/quantum-many-body-leaderboard/open-problems/pull/470)) without the parts that need opposite spins.

**Where it comes from.** The start is the state of #543, written in the numbers of the new form. To this were added the changes that training had made on 181 electrons at the same density, and then came 10 training steps on this cell. The steps are Newton steps on the energy with the measured curvature, with 1,024 walkers, on a CPU. Numbers that only rare places feel are held small.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `train/` holds the compiled engine and the training. Code and checkpoint are Apache-2.0.

## Measurement

| samples | start and burn-in | energy | halves of the run |
|---:|---|---:|---|
| 8,192 | uniform random positions, 1,420 plain moves until all were near ordinary log psi, then 200 along the drift | -14448.27 ± 0.15 | -14448.24 and -14448.31 |

The numbers of the state were fixed before, all samples count, and none is clipped. The run has 256 chains, and its error bar comes from the spread of the chain means. The raw output is in `log.txt`.

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations against the compiled engine.
- The engine is built with strict floating-point rules. At 181 electrons and rs 50, and at 136 electrons and rs 30, its log psi and gradient agree with automatic differentiation of the JAX version to 1e-10 (`train/test_fcc_precision.py`).
- Crowded starts: 128 chains began with a tight cluster of 4 to 169 electrons, squeezed to between 0.6 and 0.12 of its distances. After 2,000 plain moves all of them were back among ordinary configurations, and no chain ever had a log psi above the largest ordinary one.

## AI involvement

Claude in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
