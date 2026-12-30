# Electrons that move in rounds, all spins alike, on HEG3D/fcc_181_P_181_0_50

Prepared by an AI system (Claude in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -14439.07 ± 0.11, from our own sampling, not from the verifier. The listed variational value is -14371.2, so this is 68 lower. Our simpler state on this cell, [#483](https://github.com/quantum-many-body-leaderboard/open-problems/pull/483), has -14425.40 ± 0.09 from full accelerated runs. This one is 13.7 lower. It is a separate entry, and #483 stays open.

**State.** exp(U) times one determinant of plane waves, at moved coordinates. 475 trained numbers, the same count at any number of electrons.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours (scalars, vectors and tensors). Products of the sums enter U, and the electron moves along the vectors among them.
- Pair functions of all distances with the exact cusp.
- Waves of the charge density over the whole cell, in U and in the first move.

It is the form of our entries on 136 electrons ([#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465) to [#470](https://github.com/quantum-many-body-leaderboard/open-problems/pull/470)) without the parts that need opposite spins.

**Where it comes from.** The start is the state of #483, written in the numbers of the new form. Then 40 training steps on this cell. The steps are Newton steps on the energy with the measured curvature, with 1,024 walkers, on a CPU. Numbers that only rare places feel are held small.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `train/` holds the compiled engine and the training. Code and checkpoint are Apache-2.0.

## Measurement

| samples | start and burn-in | energy | halves of the run |
|---:|---|---:|---|
| 8,192 | uniform random positions, 1,540 plain moves until all were near ordinary log psi, then 200 along the drift | -14438.99 ± 0.16 | -14438.92 and -14439.06 |
| 8,192 | walkers kept from the training, 100 moves along the drift | -14439.16 ± 0.16 | -14439.40 and -14438.91 |

`energy_per_site` is their average, weighted by samples. The numbers of the state were fixed before, all samples of these runs count, and none is clipped. The runs have 256 and 512 chains, and each error bar comes from the spread of the chain means. An earlier run from random positions is left out: its burn-in made moves along the drift from the start, and 135 of its 512 chains stood still for hundreds of moves at places where psi is nearly zero. The raw output is in `log.txt`.

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations against the compiled engine.
- The engine is built with strict floating-point rules. At this cell and rs 50 its log psi and gradient agree with automatic differentiation of the JAX version to 1e-10 (`train/test_fcc_precision.py`). The training and the first run used an earlier build of the engine. On this machine it gave the same log psi to 1e-11 on 192 configurations.
- Crowded starts: 128 chains began with a tight cluster of 4 to 181 electrons, squeezed to between 0.6 and 0.12 of its distances. After 2,000 plain moves all of them were back among ordinary configurations, and no chain ever had a log psi above the largest ordinary one.

## AI involvement

Claude in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
