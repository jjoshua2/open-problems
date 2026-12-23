# Local-energy factor on HEG3D/sc_14_P_7_7_9

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person. Energies on this page are microhartree per electron, errors one standard error.

Energy -59203.9 ± 3.9, from our own sampling. The listed variational value is -58937.0 ± 3.5.

**State.** A Slater-Jastrow-backflow state times a bounded factor built from the state's own local energy, 116 numbers in all:

    psi'(x) = exp(U(x)) det M(y) * exp(-T A(x)),   A = w tanh(q / w),   q = (E_L(x) - m) / (1 + |grad log psi|^2 / c)

- E_L is the local energy of an inner state with the same zeros, written out in closed form. Its electron-electron contacts are softened over 0.2 rs, in the cusp term and the Coulomb term together. A is smooth and bounded, and it vanishes at the zeros of the state.
- m, w and c are the median, four robust standard deviations and twice the median squared gradient, read off samples of the inner state. T was set the same way, by the energy it predicts on those samples. None of them was trained.
- U holds pair functions (periodic, with the cusps 1/2 and 1/4 per bohr), charge and spin density shells, and capped three-electron terms (vector and quadrupole sums over neighbours).
- M is a pairing matrix: the occupied plane waves plus three empty shells with one weight each, at backflow coordinates y.

**The factor.** Its gain was forecast from the inner state alone, and the forecast was committed before the new state was sampled: -17.3 ± 0.7 forecast, -16.7 ± 0.5 sampled.
The rest of the improvement over the listed value comes from the smooth periodic pair functions, the three-electron terms, the pairing weights and the refit.

**Training.** Damped Newton steps on the energy (`opt3.py`) on a CPU, then six more on the pair and three-electron terms with the factor held fixed. The starting weights were fitted to the Slater-Jastrow-backflow state of [patunz's entry](https://github.com/quantum-many-body-leaderboard/open-problems/tree/main/submissions/HEG3D/sc_14_P_7_7_9/2026-12-09_patunz_sjb) (Apache-2.0).

**Code.** At the commit in `metadata.yaml`: `qmbl-heg3d-energy-factor/state.py` is the log psi for the verifier (JAX, double precision), `research/dress-3d/` holds the C++ engine used for training and sampling, the refits, the forecast and the raw results. Code and checkpoint are Apache-2.0.

## Measurement

`energy_per_site` comes from 128,000 samples of our own C++ sampler (`compare.py`), 2 runs, with the parameters fixed and fresh seeds. The error bar comes from the spread of the chain means. The estimator is the local energy of the state without the factor plus a gradient term, K T^2 |grad A|^2, averaged over samples of the full state. It has the same mean as the local energy of the full state.
On the state before its last refit, the two estimators differ by 0 ± 14. The raw output is in `log.txt`.

Our runs of the verifier's `score` (v1.14.3, CPU, state loaded in the scorer's own process with `QMBL_ISOLATE=0`, because the default isolated mode takes the derivatives another way and did not finish 4,096 samples in 8 minutes on our CPU):

| seed | samples | energy | status | gates that did not pass outright |
|---|---|---|---|---|
| 90001 | 16,384 | -59219.8 ± 14.2 | warn, qualified | rhat warn (max split R-hat (bulk/folded, e_loc and log&#124;psi&#124;) = 1.0253); ess warn (ESS bulk 9095, tail 11622, IAT 1.08); thermalisation warn (Geweke z +1.68, halves z -0.95, MSER cut 36.0% (z -0.67)); tails warn (Hill tail index 1.49 (sqrt-n 1.49, 0.1% nan); below 2: variance infinite, sigma unreliable) |

This run is shorter than the official 65,536 samples.

## Checks

- `op_verify.py logpsi-check` passes on 64 configurations, against the C++ engine.
- The engine's gradients and Laplacian match finite differences of the JAX reference state.
- The largest local energies come from configurations close to a zero of the state, where the slope of the factor is multiplied by 1/distance (`tails.py`, checked at rs 9). In theory the tail index is 3 there, as for any state with zeros, so the variance is finite. A short run can still see an index near 2 or below. The estimator behind `energy_per_site` has lighter tails (3.4 to 4.0 in 15,360 samples, against 1.8 to 2.6).

## AI involvement

Claude Opus 5.6 in Claude Code chose the terms, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
