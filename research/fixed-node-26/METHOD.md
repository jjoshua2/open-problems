# A state that carries its own local energy

Prepared by an AI system (Claude), not checked by a person. Research only: no official verifier run yet. Energies are microhartree per electron, errors one standard error.

Take any trial state, compute its own local energy a short way along the path its electrons drift, and multiply the state by a bounded function of it. No training, one or two numbers, both read off samples of the parent.

## The formula

Positions x in units of rs, `K = 5e5/(N rs^2)`, so per electron `E_L = V - K(lap log psi + |grad log psi|^2)` in microhartree. The same K holds in 2D and 3D.

```
log psi'(x) = log psi(x) - sum_k t_k A(x_k)
x_0 = x,   x_{k+1} = x_k + f_i g_i,   g_i = grad_i log psi(x_k),   f_i = 4 K dt / (1 + sqrt(1 + 4 K dt |g_i|^2))      (drift 2 K dt g, limited)
A = w tanh(q / w),   q = (E_L - m) / (1 + |grad log psi|^2 / c)
```

- `m` = median of E_L, `w` = 4 robust standard deviations of E_L (4 x 1.4826 x median |E_L - m|), `c` = 2 x median of |grad log psi|^2, all from the parent's samples.
- **One number:** `A(x)` at the starting point, strength `t_0`. In the code: `tw = [1, dt, w, m, c, t_0]`.
- **Two numbers:** `x_0` and `x_1` with their own `t_0, t_1`, here with dt = 1e-3: `tw = [2, dt, w, m, c, t_0, t_1]`.
- **Midpoint, one number:** A only at `x_mid = x + drift for T/2`, with the same T as strength: `tw = [2, T/2, w, m, c, 0, T]`. It does as well as two numbers and is what I use now.
- The `tanh` bounds the factor. The division makes A vanish at the zeros of psi, where E_L diverges with opposite signs on the two sides.

Why: to first order, what a state is missing at fixed zeros is the integral over time of E_L along drifting random walks that start at x. The formula replaces that integral by one or two points. Using the local energy to improve a state is an old idea: [Holzmann, Ceperley, Pierleoni and Esler 2003](https://arxiv.org/abs/cond-mat/0304165) used one such step on paper to derive the shape of three-body and backflow terms. My short literature search found nobody evaluating it directly as the state, which doesn't prove it is new.

## The numbers t_k and the forecast

Everything comes from samples of the parent, before the new state is ever sampled (`dress.predict`):

1. `f_k = cov(A_k, E_L)` and `G_kl = K <grad A_k . grad A_l>`, then `t = G^-1 f`.
2. Forecast: with `chi = -sum t_k (A_k - mean)`, the exact variational energy is `<e^{2 chi} (E_L + K |grad chi|^2)> / <e^{2 chi}>`. Gain = that minus `<E_L>`, error by jackknife over chains.
3. `|grad chi|^2` is cheap: 8 random orthonormal directions out of N x dim, central differences, scaled by N x dim / 8.

Then sample psi' itself and compare. `E_L + K |grad chi|^2` averaged over psi'^2 has the same mean as the true local energy of psi' and needs one derivative less.

| Cell | Parent | Form | Forecast gain | Sampled gain |
|---|---|---|---:|---:|
| 26 electrons, rs 30 | refitted zeros, three-electron field | one number | -20.4 ± 1.1 | -21.7 ± 1.1 |
| 42 electrons, rs 30 | patunz's published state | one number | -49.9 ± 12.4 | -53.9 ± 7.3 |
| 42 electrons, rs 30 | patunz's published state | two numbers | -83.6 ± 9.5 | -87.2 ± 14.4 |
| 26 electrons, rs 30 | smooth state (`data/smooth26_alone.npz`) | midpoint, T = 2e-3 | none written down | -21.7 ± 1.6 |

By reweighting only, the midpoint form gives -22.8 ± 0.7 at 26 electrons (T = 2e-3) and -82 ± 7 at 42 (T = 5e-3 to 6e-3, scan in `midpoint.py`).

The 42-electron forecasts were committed before sampling (`data/dress42_*.json`, commit 941654c) and used 64 chains of 96 samples. They are weighted averages with an effective sample of 40 to 57 percent, so in larger cells check that number first. At 26 electrons the missing energy at fixed zeros is about 53, so one number recovers about 40 percent of it.

The gain depends on what the parent is missing. A better parent gains less: do not add it to other improvements.

## Going further: refit around the factor

`psi' = psi_theta exp(-T A[psi_phi])` with separate parameters in front (theta) and inside (phi). Gradient: `dE/dtheta = 2 cov(e, O) + 2 K <grad chi . grad O>`, `e = E_L + K|grad chi|^2`, `O = d log psi / d theta`. At 26 electrons, refitting the front with the factor frozen gave another -11.5 ± 2.0.

## What went wrong, so you can avoid it

- **Kinks in the parent.** patunz's pair polynomials stop at half the box with a jump in the third derivative. E_L then has a kink, and the kinetic energy of psi' a surface term that samples never see: about -309 at 26 electrons and +754 at 42 (`kink.py`). The energies in the table are free of it, because they use the gradient form, but such a state must not be entered. Every pair function has to be smooth: here Gaussians `exp(-tau/w^2)` of a periodic `tau ~ r^2/2`, plus a cusp term `r e^{-r^2}` (`jstate.py`, start values from `smooth.from_polynomials`). Check any other cutoff in your parent, such as a three-body range.
- **No fade.** With only the `tanh`, A jumps from -w to +w across every zero of psi.
- **Zeros of the inner and outer state drifting apart.** The factor is steep at the zeros of phi. That is harmless only because psi vanishes at the same place. A free refit of phi took the spread of the energy from 290 to over 4,000, most likely for this reason. Keep the parameters that move the zeros shared.
- **Contact of two electrons, untested below rs 30.** At zero distance the direction of the drift is undefined, so the factor's gradient grows like 1/r there. At rs 30 electrons never get that close. At high density, damp the drift and the factor at contact and look at the spread of `K|grad chi|^2` against the smallest distance.
- **Unbounded products of forces** instead of the bounded A are unstable under reweighting.
- **Plain Newton steps on 160 parameters with 4,000 samples** raised the energy by 100 and more. `newton.py` moves along a mode only as far as it stands out of its noise.

Cheap sampling: `fn.svmc` moves with psi_theta^2 and tests the factor once per 24 moves. 80 to 90 percent of the tests pass, so it costs far less than testing at every move.

## On a lattice

The same argument works with one change. For `psi' = psi e^{chi}` and off-diagonal elements `H_xx'`:

`E' = <e^{2 chi} [E_L(x) + 1/2 sum_x' (-H_xx' psi(x')/psi(x)) (e^{chi(x') - chi(x)} - 1)^2]> / <e^{2 chi}>`

This is exact (checked numerically on random matrices). So `G_kl = 1/2 <sum_x' (-H_xx' psi(x')/psi(x)) dA_k dA_l>` replaces `K <grad A_k . grad A_l>`, and `t = G^-1 f` and the forecast carry over. There is no drift path: start with `A(x)` itself. `exp(-t E_L)` is the version of a Lanczos step `1 - alpha E_L` that keeps working as the system grows. Untested by me.

## Files

`jstate.py` (smooth state in JAX, closed-form gradient and Laplacian, the factor), `engine.cpp` with `clock.h` (the same in C++, 2D, balanced spins), `fn.py` (Python side: `svmc`, `dvmc`, `denergy`, `clocks`), `dress.py` (settings, forecast, direct run), `run42.py` (the 42-electron test), `smooth.py` (conversion of a published state), `newton.py` (refit), `compare.py` (paired differences), `test_jstate.py`, `test_clock.py`, `test_engine.py`. Weights: `data/smooth26_alone.npz` and `data/dressed26_a.npz`. Set `NE` to the electron number. Licence Apache-2.0. Starting weights: patunz (Apache-2.0), then ChatGPT Codex's refit.
