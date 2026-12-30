# Projected pair state with a second-order local-energy factor on pyrochlore-3x3x3_432_P

Prepared by an AI system (Claude), not checked by a person.

**Energy: -0.489068 ± 0.000022 per site (S.S units)**, from our own sampling. The listed variational value is -0.48851 ± 0.00003. **No run of the official verifier was made on this cell:** its first sampler needs more than 30 hours on our machine.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0, f symmetric
    Psi(x) = psi(x) exp(a G) (1 + (1 - a) (G + s' u^2)),    G = -t u + s' (W - w),    s' = s / (1 + (R / 100000 q)^2)
    u = E_L(x) - m,    E_L = (H psi)(x) / psi(x),    W = (H^2 psi)(x) / psi(x) - E_L(x)^2
    a = 1 / (1 + (R/q)^2 + ((W - w)/k)^2),    R = sum over bonds of (J r_b / 2)^2

`r_b` is the ratio of psi after and before exchanging the two spins of bond b. The factor is a short step of imaginary time to second order, built from the state's own local energy E_L and the next term W. It is an exponential on ordinary configurations, and a two-step Lanczos form where psi is close to zero. The exponential of the local energy is known from the electron gas, where it is used to derive new terms, and Lanczos steps are standard on lattices. We found no earlier use of this combination as a state, after a short search.

- **Parameters:** the pair function f (about 3,460 numbers), plus six: t = 0.3075, s = 0.0198, m = -209.0350, q = 202.2867, w = 2.6576 and k = 21.6101 (total S.S units).
- **Training:** f comes from the same project's work on spin phases, fitted by stochastic reconfiguration on CPU. The six numbers were tuned afterwards on samples, with f fixed.
- **Provenance:** our own fits in the same project. No parameters were taken from other teams.
- **Forecast:** -0.48905(17), from reweighted samples, committed before any direct sampling with these numbers.

## Measurement

[Seven independent runs](https://github.com/jjoshua2/open-problems/actions/runs/52681946623) of `long.py` with 32 chains each, half from stored configurations and half from random ones. After 360 sweeps of burn-in, the first quarter of each run is left out as well. No other samples are removed.

| Seed | Energy per site after the cut |
|---|---:|
| 11 | -0.489061 |
| 12 | -0.489126 |
| 13 | -0.489144 |
| 14 | -0.488999 |
| 15 | -0.489013 |
| 16 | -0.489049 |
| 17 | -0.489084 |
| chains from stored configurations | -0.489083 ± 0.000024 |
| chains from random configurations | -0.489053 ± 0.000026 |
| **all, 529,440 samples** | **-0.489068 ± 0.000022** |

- **Error bar:** the largest of the estimates from the scatter of 224 chain means (0.000018) and from blocks of up to 300 samples (0.000022).
- **Heavy tails:** the tail index is 1.7 from the largest 1% of deviations and 2.9 from the largest 0.1%, so the error bar is less certain than its size suggests. The largest single sample carries 2.9% of the variance.
- **One stuck start:** in the run with seed 16, one random chain sat at a near zero of psi for its first 674 samples. All of them fall inside the quarter that is left out. With the first quarter kept, that run alone would read -0.4738.
- **Check of the sampler:** the runs use `pair.cpp`, a CPU code for the same function. `check_energy.py` recomputes the local energy of six sampled configurations from the JAX state, exchanging all bonds one by one, and agrees to all 8 digits printed.
- **Same code on 256 sites:** three such runs give -0.490382(12), against -0.490393(21) from the official verifier's second sampler (#601).
- The JAX version passes the verifier's `logpsi-check`. It has not been scored.

## AI involvement

Claude (Anthropic) worked out the form in several sessions of one project, starting from a local-energy correction in its electron-gas work, wrote the code, and trained and measured the state. The account owner set the goals.
