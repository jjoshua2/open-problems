# Pair lifts on HEG3D/sc_54_P_27_27_15

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -40364.6 ± 1.3, from our own sampling. The listed variational value is -40175.0 ± 1.2.

**State.** A Slater-Jastrow-backflow state times a sum over correlated two-electron excitations, 131 numbers in all:

    psi(x) = exp(U(x)) D_up(y) D_down(y) [1 + sum over lifts c_class R_up(a -> A) R_down(b -> B)],   A + B = a + b

- In a lift, an up electron goes from an occupied plane wave a to an empty one A while a down electron goes from b to B, and the total momentum stays the same. R(a -> A) is the ratio of the Slater determinant with wave a replaced by A to the original one, at backflow coordinates y.
- All 6,468 lifts with an energy A² + B² - a² - b² up to 6 (in units of (2π/L)²) are included. They use 66 empty waves. Lifts related by symmetry share one coefficient, which leaves 69 numbers. A class is the lift energy, the four shells, the momentum transfer and whether a + b = 0.
- The sum changes where the state is zero, which pair functions cannot do.
- U holds pair functions (periodic, with the cusps 1/2 and 1/4 per bohr), charge and spin density shells, and capped three-electron terms (vector and quadrupole sums over neighbours).

**Training.** Newton steps on the energy (`newton.py`) on a CPU, all parameters together. The curvature is taken from gradients of the parameter derivatives, which stays accurate for parameters that move the zeros. The step length is checked by reweighting. The start was our earlier state without lifts, which itself started from the Slater-Jastrow-backflow state of [patunz's entry](https://github.com/quantum-many-body-leaderboard/open-problems/tree/main/submissions/HEG3D/sc_54_P_27_27_15/2026-12-09_patunz_sjb) (Apache-2.0).

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-pair-lifts/state.py` is the log psi for the verifier (JAX, double precision), `research/pair-lifts-3d/` holds the C++ engine used for training and sampling, the refit and the raw results. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from 51,200 samples of our own C++ sampler (`energy.py`), 2 runs, with the parameters fixed and fresh seeds. The estimator is the local energy. The error bar comes from the spread of the chain means. The raw output is in `log.txt`.

Our runs of the verifier's `score` (v1.14.3, default settings, CPU):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| 90001 | 65,536 | -40360.7 ± 1.5 | warn, qualified | thermalisation warn (Geweke z -0.17, halves z +0.11, MSER cut 11.8% (z -1.78)) |

## Checks

- `op_verify.py logpsi-check` passes on 64 configurations, against the C++ engine.
- The gradients and Laplacian of the lifts in the engine match automatic differentiation of the JAX version (`test_lifts.py`).
- `state.py` has its own rules for some derivatives, which make the kinetic energy much cheaper. `check.py` next to it compares them with plain automatic differentiation: gradient and Laplacian agree to rounding.

## AI involvement

Claude Opus 5.6 in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
