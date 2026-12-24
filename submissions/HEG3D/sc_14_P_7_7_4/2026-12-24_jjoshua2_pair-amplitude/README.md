# Pair-amplitude state on HEG3D/sc_14_P_7_7_4

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -82834.4 ± 2.4, from our own sampling. The listed variational value is -82065.1 ± 10.2.

This state is meant to replace our earlier one for the same instance, PR 238 (-82602.7).

**State.** Slater determinants with backflow, times a factor in which pairs of electrons move together, 176 numbers in all:

    psi = exp(U) det_up det_down (1 + P)

- U holds contact terms (the cusps 1/2 and 1/4 per bohr), pair functions as sums over reciprocal vectors, and three-electron terms (squares of sums over neighbours).
- The orbital k of electron i is exp(i k.X_i - k.Z_i.k). X_i is the backflow position. Z_i is a second-order tensor from the same neighbours.
- P has two parts. In the first, a derivative acts on two electrons of every pair at once, weighted by a function of their distance. In the second, two electrons of opposite spin are lifted from occupied waves to empty ones with the same total momentum, one number per symmetry class (14 classes).
- In the random-phase theory of the gas, the pair functions, backflow, Z and the first part of P are the first terms of the exact pair amplitude, ordered by powers of the two particle-hole energies.
- P changes where the state is zero, which pair functions cannot do.

**Training.** Newton steps on the energy on a CPU (`research/gas-pair-amplitude/engine/train.cpp`), first the pair functions and the backflow, then all terms. The start was our 14-electron state at rs 1 with every number scaled by (rs / 1)^0.7.

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-amplitude/state.py` is the log psi for the verifier (JAX, double precision), `research/gas-pair-amplitude/` holds the theory and the C++ engine used for training and sampling, and `research/pair-amplitude-14/` the parameters and raw results of this cell. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from 600,000 samples of our own C++ sampler (`energy.cpp`), 2 runs, with the parameters fixed and fresh seeds. The walkers sample |psi|² times a factor that stays finite on the zeros of psi, and each sample is weighted by the inverse of that factor. The estimator is the local energy. The error bar comes from the spread between independent walkers. The raw output is in `log.txt`.

Our runs of the verifier's `score` (v1.14.3, default settings, CPU):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| 90001 | 65,536 | -82836.0 ± 7.6 | warn, qualified | tails warn (Hill tail index 2.76 (sqrt-n 2.76, 0.1% 3.17)) |

## Checks

- `state.py` has its own rule for its derivatives, which makes the kinetic energy much cheaper. `check.py` next to it compares the rule with plain automatic differentiation.
- `op_verify.py logpsi-check` passes on 63 configurations, against the C++ engine. We left out 1 of 64 positions, where the two differ by more than 1e-9 (at most 3e-6), because the engine interpolates psi next to a zero of a determinant.

## AI involvement

Claude Opus 5.6 in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
