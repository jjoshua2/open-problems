# A state that carries its own local energy

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, errors one standard error, all from my own sampling unless an official verifier run is named.

Take a trial state, compute its own local energy a short way along the path its electrons drift, and multiply the state by a bounded function of it. The settings come from samples of the plain state by formula, and the gain can be forecast before the new state is sampled.

## The formula

Positions x in units of rs, `K = 5e5/(N rs^2)`, so per electron `E_L = V - K(lap log psi + |grad log psi|^2)`. The same K holds in 2D and 3D. The plain state is `phi = e^U D`: U has all smooth terms, D the zeros.

```
log psi'(x) = log psi(x) - T u / (1 + (u / w)^2),      u = E_L(y) - (1 - a(y)) (n(y) - h) - m
y           = x + K T0 [grad U(x) + a(x) grad log|D|(x)]
a           = 1 / (1 + q / c),    q = (sum_i |grad_i log|D||^4)^(1/2)
n           = -K (lap D + 2 grad U . grad D) / D       the part of E_L that diverges at the zeros
```

Why: to first order, what a state is missing at fixed zeros is the integral over imaginary time of E_L along drifting random walks that start at x. The formula replaces that integral by one point, reached by the drift for half the time. Using the local energy to improve a state is an old idea: [Holzmann, Ceperley, Pierleoni and Esler 2003](https://arxiv.org/abs/cond-mat/0304165) used one such step on paper to derive the shape of three-body and backflow terms. My short literature search found nobody evaluating it directly as the state, which doesn't prove it is new.

At a zero of psi, `grad log|D|` and n diverge and nothing else does. The fade a takes the first to zero and the second to a constant h, so u and y are smooth through the zero, psi' keeps the zeros of psi and has no kinks. q is large only when some electron is next to a zero, so an ordinary position is not touched. With h above zero the factor makes positions next to a zero a little less likely.

| Setting | Rule, from samples of the plain state |
|---|---|
| T, strength | `d N / (20 t)`, t = kinetic energy per electron, d = dimension: the inverse energy of five quanta of the mean zero-point motion (`4 t / d` each). After a joint refit T comes out about 1.6 times that |
| T0, drift | `0.7 T` |
| m, centre | median of E_L |
| w, bound | 11 robust standard deviations of E_L. Before 2026-12-24 01:40 UTC it was `4 sqrt(3)`; in the entry for 26 electrons it still is |
| c, fade | `15 x median of q`. It is not critical: 40 to 160 changes the gain by at most 2 |
| h, level at the zeros | median of n, about the kinetic energy of free electrons. Until 2026-12-24 04:10 UTC it was 0 for a plain state; so it is in the entry for 26 electrons and in the forecasts below |

**The level at the zeros.** Away from the zeros n has a typical value, 4,100 at 26 electrons, rs 10, with half of the samples between 3,300 and 4,800. With h = 0 the factor therefore makes a narrow dent at every zero: 0.03 rs wide and 0.3 to 0.5 deep in log psi', with local energies up to several thousand times the usual spread next to it. With h = median of n the dent is gone. On the same samples the unfitted factor then gains 49.6 ± 3.0 instead of 32.8 ± 4.1. Joint refits at rs 30 had moved h to 542 (26 electrons) and 649 (42) by themselves; free electrons have 556.

## Forecast and test

`forecast.py` samples the plain state, sets the numbers and averages with weights: with `chi = log psi' - log psi` the exact energy is `<e^{2 chi} (E_L + K |grad chi|^2)> / <e^{2 chi}>`. It needs first derivatives of chi only. The forecast is committed before the new state is sampled.

| Cell | Plain state | Form | Forecast gain | Sampled gain |
|---|---|---|---:|---:|
| 26 electrons, rs 30 | refitted zeros, three-electron field | first form, no drift | -20.4 ± 1.1 | -21.7 ± 1.1 |
| 42 electrons, rs 30 | patunz's published state | first form, no drift | -49.9 ± 12.4 | -53.9 ± 7.3 |
| 42 electrons, rs 30 | patunz's published state | first form, two points | -83.6 ± 9.5 | -87.2 ± 14.4 |
| 42 electrons, rs 30 | refitted smooth state | smooth form, T = d N / (8 t) | -11.1 ± 2.7 | -15.7 ± 3.0 |
| 21 polarized electrons, rs 30 | refitted smooth state | the form above, w = 4 sqrt(3), h = 0 | -8.1 ± 0.3 | -7.8 ± 0.2 |
| 26 electrons, rs 50 | refitted smooth state | the same | -14.8 ± 0.6 | -15.0 ± 0.7 |
| 26 electrons, rs 20 | refitted smooth state | the form above, h = 0 | -28.6 ± 1.7 | -29.8 ± 1.5 |
| 42 electrons, rs 30 | refitted state with ripples | the form above, h = 0 | -22.6 ± 1.1 | -21.9 ± 0.7 |
| 26 electrons, rs 20 | refitted state with ripples | the form above | -37.2 ± 0.7 | -38.1 ± 0.8 |

The first four rows are earlier forms with the same idea. The first had a `tanh` for the bound and a drift that was limited, not faded. The smooth form of the fourth row faded the whole factor with `|grad log psi|^2`, which is not small at ordinary positions either. On the same samples of the plain 26-electron state it gains 34.8 and the present form 32.4 to 33.4 in first order, with the other parameters following. The present form has a much weaker tail of huge energies near the zeros: a random position there carries 10 to 20 times less.

A better plain state gains less: do not add the gain to other improvements.

## Refit around the factor

`psi' = psi_theta exp(-T A[psi_phi])` with separate parameters in front (theta) and inside (phi). The parameters that set the zeros are shared, because the factor is steep at the zeros of phi. T, T0, m and h are fitted, w and c are held. `newton.py` takes Newton steps: for `log psi -> log psi + d.O` the energy is `E + d.f + d.G.d` with `f = 2 cov(E_L, O)`. What it takes to make them work:

- **The right curvature for the zeros.** `G = K <grad O grad O^T>` is right for smooth terms only. A parameter that moves the zeros has O ~ 1 / distance, and G comes out far too large, so the refit thinks that moving zeros is expensive. For these, `G = <psi O (H - E) psi O> / <psi^2> = K <Q Q^T> + <(V - E) O O^T>` with `Q = grad(psi O) / psi`, from differences of `psi O` along random directions. This gained another 9.9 ± 3.9 at 26 electrons, rs 10, on the same samples.
- **The error of the curvature** is added to it as a matrix, so that no direction counts as soft for lack of samples.
- **The noise of the gradient decides how far to go.** It grows with the spread of the local energy: about 20 times stronger at rs 10 than at rs 30. Every step is therefore tested on groups of chains that did not choose it, and the damping and the threshold are the ones that do best there. Before that, refits at rs 10 followed noise and raised the energy by 100 and more.
- **Distances without samples.** The first refit at rs 10 changed the pair function below 0.3 rs, where it had no samples, and the next state fell into it (7,600 up). Now the pair function has a weak prior at all distances, and a step must keep 80% of the effective samples.
- **Fast exact energies.** The Laplacian of the factor comes from second differences along 16 probes instead of all 2N coordinates (`fn.mover_probe`). Each probe moves several electrons that are far apart, where the second derivatives between them are small: they fall from about 20 for neighbours to 1 to 3 beyond 4 rs. No bias (-0.5 ± 1.1 at 42 electrons), noise 25 per sample against a spread of 52 to 100, a quarter of the cost at 42 electrons.

26 electrons, rs 30, with h = 0: **-31982.3 ± 0.7**, three measurements together (stored starts -31982.9 ± 1.1, random starts -31981.6 ± 1.0, the verifier's protocol -31982.8 ± 1.5). This is the state of the entry. Our open entry [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) states -31962.1 ± 1.4 and the listed one is -31849.9 ± 0.4.

With h fitted (542) and w at 11 robust deviations, a second joint refit lies 2.7 ± 0.9 lower on the same samples, so near -31985.

42 electrons, rs 30, with ripples (below): **-31966.6 ± 0.6**, two measurements (stored starts -31967.0 ± 0.9, random starts -31966.2 ± 0.8). The plain state is at -31931.6 ± 1.0, the unfitted factor brings it to -31951.1 ± 1.8. Our open entry [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) states -31923.5 ± 5.0, the listed one is -31840.9 ± 0.4. The floor for our zeros is -31977.6 ± 1.4 (branch `claude/project-thread-lvyxf2`).

**Guided samples.** Next to a zero E_L and the derivatives of the parameters that move it go like one over the distance, so averages over psi'^2 hang on a few samples: with an earlier form 12 of 16,384 positions held 78% of the variance. The refit therefore samples `psi'^2 (1 + |grad log|D||^2 / b)` and weights each sample back (`newton.weights`), and nothing needs to be cut off. Without this, refits moved towards states with rarer and larger outliers. How strong the guide is hardly matters for the energy, but it does for the forces on the zeros: at 26 electrons, rs 10, their noise falls from 4,570 with b = c / 1.7 (used until 2026-12-24 05:30 UTC) to 2,910 with b = c / 26, a tenth of the usual `|grad log|D||^2`.

The local energy of psi' itself (all second derivatives, `fn.mover_energy`) has half the spread of `E_L + K |grad chi|^2`: 165 against 314. A sample of it is worth four.

## Checks for every state

- **Finite differences of psi** (`measure.py`, `gates.py`). QMBL's verifier compares automatic second derivatives with differences of psi itself over 2e-4 rs. This finds jumps and kinks however weak. The first version failed it (largest error 2.7e-3 hartree, limit 1e-3): see below.
- **Hidden steps.** Sampling cannot see the kinetic energy of a jump or a kink, so a state with one looks too good. For a smooth state `K <-lap log psi - 2 |grad log psi|^2>` is zero, and the local energy of psi' and `E_L + K |grad chi|^2` have the same mean. `transfer.flux` and `newton.py alone` print the first. For the 26-electron state the second difference is 5.5 ± 9.6 on 2,048 samples.
- **Squeezed starts** (`compressed.py`): 64 of 64 chains at 26 electrons that started squeezed to 0.2 to 0.85 of their size came back to the usual energy and log|psi|.
- **Same numbers three ways** (`test_cells.py`): engine, closed forms and automatic derivatives, for 21, 26, 37, 42, 57 and 58 electrons, polarized and not.

## Ripples in the pair function

Seven Gaussians per spin pair looked flexible enough. A screen of 561 smooth terms at 42 electrons, rs 30, found that most of what the plain state missed was in the pair function itself: a damped oscillation in the distance. The state now has `sum_n c_n L_n(z) e^{-z/2}`, `z = 2 tau / 0.75^2`, n = 1 to 12, for like and unlike spins (`ur`). In units of rs the same functions serve every cell. The plain energy went from -31914 ± 2 to -31931.6 ± 1.0 at 42 electrons and from -31937 ± 2 to -31947 ± 1 at 26. Repeating the screen, more pair functions and density waves gain 0.0 ± 0.2. The same ripples in the backflow gain nothing.

## A pattern in the fitted zeros: they move with the state's own force

The backflow moves the positions in the determinant by `K_i = grad_i sum_j Y(r_ij)`, and the force of the smooth part is `F_i = grad_i sum_j u(r_ij)`. In our refitted states the two are proportional wave by wave, `Y_k = lambda_k u_k`, and `lambda_k` in units of `1 / sqrt(2 rs)` (the time scale of a plasma oscillation, in positions of units rs) is nearly the same function of k at rs 10 to 50, for 26 and 42 electrons and for 21 polarized ones: about 0.95 at k = 0.7, 0.7 at k = 1, 0.5 at k = 2, 0.2 at k = 3.

Perturbation theory gives such a law without a fitted number. A density wave k pushes a pair (p, p + k) out of the filled shells, and the answer lasts as long as the wave and the pair take to dephase:

`lambda(k) = 2 kappa <(k.p)^2 / (omega(k) + kappa (k^2 + 2 k.p))> / <(k.p)^2>`, over filled p with p + k empty, `kappa = 1 / (2 rs^2)`,

with `omega = kappa sqrt((k^2 / S0)^2 + 2 k / (rs^3 kappa^2))` for density waves, `omega = kappa k^2 / S0` for spin waves and S0(k) the structure factor of the filled shells. Fitted over formula: 0.8 to 1.1 for density waves with k up to 2.2, 0.35 to 0.7 near k = 3; 0.6 to 2 for spin waves, about 1.4 on average.

What it is worth at 26 electrons, rs 30, with the same positive factor: no backflow -31857.6 ± 4.6, the formula -31903.9 ± 4.3, fitted zeros -31952.2 ± 3.0. So half of the gain follows from the law. The rest is in the short-range part and the spin part. `backflow_law.py` prints the table for any state and samples the three energies.

## What the factor replaces

560 explicit terms for three and four electrons at once (chains, stars, waves of bond order and strain, pairs of cell angles) would lower the plain 26-electron state by 14.7 ± 1.3 in first order. With the factor in place the same terms gain 0.4. The factor gains about 35. So one formula with five numbers stands in for the smooth many-electron terms one would otherwise add by hand, and more.

## What is still missing at 26 electrons, rs 30

Projection with 512 branching walkers (`fn.dmc`, time step 10) gives the lowest energy that a set of zeros allows: -31997.9 ± 0.8 with the zeros of the plain state, -31997.1 ± 0.5 with those of the refitted state. The refit hardly moved the zeros: the two states disagree about the sign on 0.05% of psi^2, while leaving out the backflow changes it on 1.9%. So about 15 are missing in the smooth factor.

- **It is fast motion.** Imaginary time that starts from psi' lowers the energy by 8.8 ± 0.5 within 50 atomic units, 12.3 ± 0.8 within 150 and about 16 in all. The factor's own T is 64 atomic units.
- **Better zeros gain nothing once the factor is there.** In the plain state, moving the determinant's positions along the force of U (one number) gains 3.9 ± 0.9 and 2.4 ± 2.5 on two groupings of the samples, repeated backflow 3.6 ± 0.6, both with a three-electron force 6.0 ± 0.7. With the factor the same terms gain 0.0 to 0.35 each (4,096 samples), 0.1 for the first: `-T E_L` already contains it. An earlier version of this page gave small numbers for the plain state too. They came from the wrong curvature (above). At higher density this may be different.
- **Other terms that do not catch it:** a swap of an up and a down spin 0.05; 30 other drift paths 0.1 to 0.3 each; other functions of u nothing.
- **What does:** h about 2, now part of the form. Weights of their own for `|grad U|^2` and `grad U . grad log|D|` in u 1.2 ± 0.1 (8% and 25% more weight), not used yet. The local energy of psi' itself, faded near the zeros: 6.0 ± 0.5 at about 100 times the cost.

## What went wrong, so you can avoid it

- **A kink where a pair is half a cell apart.** The contact term `r e^{-r^2}` took the distance to the nearest image, so its slope jumped by 3e-6 at half the cell. In a plain state that is invisible, but the factor contains second derivatives, and there it became a step. The verifier's finite differences found it. Now `r = sqrt(2 tau)` with a periodic tau, everywhere.
- **A capped term that saturates.** The three-electron field passes through a cap at 1.5. Carried over to 42 electrons, its constant was off by 21, the cap made it a step, its parameters lost their gradient and ran off to 1e9. The refit showed -31955.8, and the flux was 164 ± 26 instead of 0: not a real energy. `transfer.py` now centres the field in every cell.
- **A steep fade of the drift** (earlier form, faded with `|g|^2`). Where the fade set in late, or with all settings free in the refit, rare positions near the zeros got huge energies: the spread went from 361 to 882, later to 12,711. Where it set in early the gain was lost.
- **A fade for every electron on its own.** An electron with a small share in a zero gets an ever narrower notch.
- **Kinks in the plain state.** patunz's pair polynomials stop at half the box with a jump in the third derivative. The kinetic energy of psi' then has a surface term that samples never see: about -309 at 26 electrons and +754 at 42 (`kink.py`). Every pair function has to be smooth: here Gaussians `exp(-tau/w^2)` of a periodic `tau ~ r^2/2`, plus a cusp term `r e^{-r^2}`.
- **Different zeros inside and in front.** A free refit of phi took the spread from 290 to over 4,000.
- **A guide with a long tail in the projection.** With the front of psi' alone as the walkers' guide, whose local energy has a long low tail, the projection gave -31943.6 ± 1.7: 53 too high, with a small error bar. A plain state refitted at the same zeros (`FIX=h,flow,orb newton.py ... alone`) gave -31997.1.
- **Contact of two electrons.** At zero distance the direction of the drift is undefined. Down to rs 10 no huge local energy came from there in 4,096 samples, all came from the zeros. The 3D work on this branch's formula (`claude/project-thread-36o0v6`) needed a softened contact inside the factor at high density.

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
