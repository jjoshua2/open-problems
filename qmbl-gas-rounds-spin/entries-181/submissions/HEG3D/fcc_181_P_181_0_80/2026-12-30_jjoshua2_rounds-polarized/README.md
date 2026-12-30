# Electrons that move in rounds, all spins alike, on HEG3D/fcc_181_P_181_0_80

Prepared by an AI system (Claude in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -9436.97 ± 0.05, from our own sampling, not from the verifier. The listed variational value is -9401.2, so this is 36 lower. Our simpler state on this cell, [#486](https://github.com/quantum-many-body-leaderboard/open-problems/pull/486), has -9425.54 ± 0.08 from full accelerated runs. This one is 11.4 lower. It is a separate entry, and #486 stays open.

**State.** exp(U) times one determinant of plane waves, at moved coordinates. 475 trained numbers, the same count at any number of electrons.

- The electrons move in two rounds. In each round every electron sums short-ranged functions over its neighbours (scalars, vectors and tensors). Products of the sums enter U, and the electron moves along the vectors among them.
- Pair functions of all distances with the exact cusp.
- Waves of the charge density over the whole cell, in U and in the first move.

It is the form of our entries on 136 electrons ([#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465) to [#470](https://github.com/quantum-many-body-leaderboard/open-problems/pull/470)) without the parts that need opposite spins.

**Where it comes from.** The start is the state of #486, written in the numbers of the new form. To this were added the changes that training made at a nearby density of the same cell, and then came 16 training steps at this density. The steps are Newton steps on the energy with the measured curvature, with 1,024 walkers, on a CPU. Numbers that only rare places feel are held small.

**Code.** At the commit in `metadata.yaml`: `qmbl-gas-rounds-spin/state.py` is the log psi for the verifier (JAX, double precision), `train/` holds the compiled engine and the training. Code and checkpoint are Apache-2.0.

## Measurement

| samples | start and burn-in | energy | halves of the run |
|---:|---|---:|---|
| 8,192 | walkers kept from the training, 300 moves along the drift | -9437.01 ± 0.08 | -9436.93 and -9437.09 |
| 8,192 | uniform random positions, 1,440 plain moves until all were near ordinary log psi, then 200 along the drift | -9436.93 ± 0.08 | -9437.02 and -9436.84 |

`energy_per_site` is their average, weighted by samples. The numbers of the state were fixed before, all samples of these runs count, and none is clipped. The runs have 512 and 256 chains, and each error bar comes from the spread of the chain means. The raw output is in `log.txt`.

**The verifier's `score` has not been run on this state**, because we only have a 4-core CPU.

## Checks

- `op_verify.py logpsi-check` passes on 32 configurations against the compiled engine.
- The engine is built with strict floating-point rules. At this cell and rs 50 its log psi and gradient agree with automatic differentiation of the JAX version to 1e-10 (`train/test_fcc_precision.py`).
- Crowded starts: 128 chains began with a tight cluster of 4 to 181 electrons, squeezed to between 0.6 and 0.12 of its distances. After 5,120 plain moves 126 were back among ordinary configurations, and 2 clusters still held together at a far lower log psi. The highest log psi on the way was 3.9 above the largest of 1,024 ordinary configurations. The clusters that hold together carry no weight. In a further test of 48 clusters of 13 to 64 electrons, 7 held out, and after moves that only go uphill the highest of them was still 178 below the average log psi of ordinary configurations, whose spread is 7. One more had come apart and was still on its way up.

## AI involvement

Claude in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
