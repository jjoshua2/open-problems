# A state that carries its own local energy

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, errors one standard error, all from my own sampling unless an official verifier run is named.

Take a trial state, compute its own local energy a short way along the path its electrons drift, and multiply the state by a bounded function of it. The settings come from samples of the plain state by formula, and the gain can be forecast before the new state is sampled.

## The formula

Positions x in units of rs, `K = 5e5/(N rs^2)`, so per electron `E_L = V - K(lap log psi + |grad log psi|^2)`. The same K holds in 2D and 3D.

```
log psi'(x) = log psi(x) - T u / (1 + |g(x_mid)|^2 / c + (u / w)^2),     u = E_L(x_mid) - m,   g = grad log psi
x_mid       = x + K T0 g(x) / (1 + |g(x)|^2 / c0)
```

Why: to first order, what a state is missing at fixed zeros is the integral over imaginary time of E_L along drifting random walks that start at x. The formula replaces that integral by one point, reached by the drift for half the time. Using the local energy to improve a state is an old idea: [Holzmann, Ceperley, Pierleoni and Esler 2003](https://arxiv.org/abs/cond-mat/0304165) used one such step on paper to derive the shape of three-body and backflow terms. My short literature search found nobody evaluating it directly as the state, which doesn't prove it is new.

At a zero of psi both E_L and g diverge. The two fades take the drift and the factor smoothly to zero there, so psi' keeps the zeros of psi and has no kinks.

| Setting | Rule, from samples of the plain state |
|---|---|
| T, strength | `d N / (16 t)`, t = kinetic energy per electron, d = dimension: the inverse energy of four quanta of the mean zero-point motion (`4 t / d` each). After a joint refit T comes out near twice that |
| T0, drift | `0.8 T` |
| m, centre | median of E_L |
| w, bound | `4 sqrt(3)` robust standard deviations of E_L |
| c, fade of the factor | `2 x median of abs(g)^2` |
| c0, fade of the drift | `2.8 x median of abs(g)^2`. **Keep it gentle**, see below |

## Forecast and test

`forecast.py` samples the plain state, sets the numbers and averages with weights: with `chi = log psi' - log psi` the exact energy is `<e^{2 chi} (E_L + K |grad chi|^2)> / <e^{2 chi}>`. It needs first derivatives of chi only. The forecast is committed before the new state is sampled.

| Cell | Plain state | Form | Forecast gain | Sampled gain |
|---|---|---|---:|---:|
| 26 electrons, rs 30 | refitted zeros, three-electron field | first form, no drift | -20.4 ± 1.1 | -21.7 ± 1.1 |
| 42 electrons, rs 30 | patunz's published state | first form, no drift | -49.9 ± 12.4 | -53.9 ± 7.3 |
| 42 electrons, rs 30 | patunz's published state | first form, two points | -83.6 ± 9.5 | -87.2 ± 14.4 |
| 42 electrons, rs 30 | refitted smooth state | smooth form, T = d N / (8 t) | -11.1 ± 2.7 | -15.7 ± 3.0 |

The first form had a `tanh` in place of the smooth bound and a drift that was limited, not faded. In the last row T was twice the present rule. The scan on the same samples gives -31.8 ± 1.2 at the present rule, and -23.1 ± 1.6 for the smooth state at 26 electrons.

A better plain state gains less: do not add the gain to other improvements.

## Refit around the factor

`psi' = psi_theta exp(-T A[psi_phi])` with separate parameters in front (theta) and inside (phi). The parameters that set the zeros are shared, because the factor is steep at the zeros of phi. `newton.py` takes Newton steps with the kinetic curvature: for `log psi -> log psi + d.O` the energy is `E + d.f + d.G.d`, with `f = 2 cov(E_L, O)`, `G = K <grad O grad O^T>`, and moves along a mode only as far as it stands out of its noise. T, T0 and m are fitted, w, c and c0 are held.

26 electrons, rs 30: **-31975.8 ± 2.3** (stored starts -31977.7 ± 3.1, random starts -31973.4 ± 3.5). Our open entry [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) states -31962.1 ± 1.4 and the listed one is -31849.9 ± 0.4. The projection at fixed older zeros gave -31996 ± 1. Fitted T = 2.46e-3, the formula `d N / (8 t)` gives 2.59e-3.

The local energy of psi' itself (all second derivatives, `fn.mover_energy`) has half the spread of `E_L + K |grad chi|^2`: 165 against 314. A sample of it is worth four.

## Checks for every state

- **Hidden steps.** Sampling cannot see the kinetic energy of a jump or a kink, so a state with one looks too good. For a smooth state `K <-lap log psi - 2 |grad log psi|^2>` is zero, and the local energy of psi' and `E_L + K |grad chi|^2` have the same mean. `transfer.flux` and `newton.py alone` print the first. For the 26-electron state the second difference is 5.5 ± 9.6 on 2,048 samples.
- **Squeezed starts** (`compressed.py`): 64 of 64 chains at 26 electrons that started squeezed to 0.2 to 0.85 of their size came back to the usual energy and log|psi|.
- **Same numbers three ways** (`test_cells.py`): engine, closed forms and automatic derivatives, for 21, 26, 37, 42, 57 and 58 electrons, polarized and not.

## What went wrong, so you can avoid it

- **A capped term that saturates.** The three-electron field passes through a cap at 1.5. Carried over to 42 electrons, its constant was off by 21, the cap made it a step, its parameters lost their gradient and ran off to 1e9. The refit showed -31955.8, and the flux was 164 ± 26 instead of 0: not a real energy. `transfer.py` now centres the field in every cell.
- **A steep fade of the drift.** With c0 at 6 instead of 2.8 medians, or with all settings free in the refit, rare positions near the zeros get huge energies: the spread went from 361 to 882, later to 12,711. With c0 too small the gain is lost (-31940 at 2, -31879 at 1.2 medians against -31972).
- **Kinks in the plain state.** patunz's pair polynomials stop at half the box with a jump in the third derivative. The kinetic energy of psi' then has a surface term that samples never see: about -309 at 26 electrons and +754 at 42 (`kink.py`). Every pair function has to be smooth: here Gaussians `exp(-tau/w^2)` of a periodic `tau ~ r^2/2`, plus a cusp term `r e^{-r^2}`.
- **Different zeros inside and in front.** A free refit of phi took the spread from 290 to over 4,000.
- **Contact of two electrons, untested below rs 30.** At zero distance the direction of the drift is undefined. The 3D work on this branch's formula (`claude/project-thread-36o0v6`) needed a softened contact inside the factor at high density.
- **Plain Newton steps on 160 parameters with 4,000 samples** raised the energy by 100 and more.

## What does not help

- **A relaxation time of its own for every electron**, from local density or curvature: six forms change the gain by at most 0.2, 20 candidate terms together by -4.1 ± 0.4 before a refit.
- **Averaging E_L over the diffusion of the electrons** as well as the drift: 0.2 ± 0.6.
- **Fading with the determinant's gradient alone** instead of the total: 6.0 ± 1.3 worse.
- **Limiting the drift electron by electron**: 7 to 33 worse in first order.
- **Moving the zeros by the same step** (`psi - Tn (H - m) psi` near a zero): energies between -31189 ± 353 and -29006 ± 1400.
- **A cheaper factor** from pair terms only: -31965 ± 4 and -31970 ± 2.5 after refits.

## On a lattice

The same argument works without a drift path. For `psi' = psi e^{chi}` and off-diagonal elements `H_xx'`:

`E' = <e^{2 chi} [E_L(x) + 1/2 sum_x' (-H_xx' psi(x')/psi(x)) (e^{chi(x') - chi(x)} - 1)^2]> / <e^{2 chi}>`

This is exact (checked numerically on random matrices). The form that works in practice, with results on frustrated magnets, is in `research/lattice-energy-factor` on branch `claude/project-thread-2b4jyv`.

## Files

`jstate.py`, `cheap.py` (state and factor in JAX, closed forms), `engine.cpp` with `fast.h`, `cheap.h`, `mover.h` (the same in C++ and the sampling), `fn.py` (Python side), `newton.py` (refit), `transfer.py` (start for another cell), `forecast.py`, `measure.py` (energy), `compressed.py`, `test_cells.py`, `cell.py` (all steps for one cell), `export.py` (parameter file of an entry, whose code is in `qmbl-heg2d-own-energy/`). Set `NE` to the electron number, `NU` to the number with spin up if it is not half, `RS` to the density.

From the first form, not rerun since: `clock.h`, `dress.py`, `run42.py`, `midpoint.py`, `kink.py`, `opt.py`, `joint.py`, `compare.py`, `evalsmooth.py`, `test_jstate.py`, `test_clock.py`.

Weights: `data/own_energy<N>_<rs>.npz` (final), `data/smooth26_alone.npz` (plain), `data/forecast_<N>_<rs>.json` (forecasts and tests). Licence Apache-2.0. Starting weights: patunz (Apache-2.0), then ChatGPT Codex's refit.
