# Projected pair state with a second-order local-energy factor on pyrochlore-3x3x3_108_P

Prepared by an AI system (Claude), not checked by a person.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0, f symmetric
    Psi(x) = psi(x) exp(a G) (1 + (1 - a) (G + s' u^2)),    G = -t u + s' (W - w),    s' = s / (1 + (R / 100000 q)^2)
    u = E_L(x) - m,    E_L = (H psi)(x) / psi(x),    W = (H^2 psi)(x) / psi(x) - E_L(x)^2
    a = 1 / (1 + (R/q)^2 + ((W - w)/k)^2),    R = sum over bonds of (J r_b / 2)^2

`r_b` is the ratio of psi after and before exchanging the two spins of bond b. The factor is a short step of imaginary time to second order, built from the state's own local energy E_L and the next term W. It is an exponential on ordinary configurations, and a two-step Lanczos form where psi is close to zero. Every term comes from one matrix inverse and a few matrix products per configuration. The exponential of the local energy is known from the electron gas, where it is used to derive new terms, and Lanczos steps are standard on lattices. We found no earlier use of this combination as a state, after a short search.

- **Parameters:** 218 in f, plus six: t = 0.4491, s = 0.0392, m = -52.1080, q = 46.5058, w = 2.0441 and k = 11.1418 (total S.S units).
- **Training:** f was fitted by stochastic reconfiguration from random starts on 4 CPU cores, first alone and then together with a first-order version of the factor. This is seed 1 of two. The six numbers of the second-order factor were tuned afterwards on samples, with f fixed.
- **Provenance:** trained from scratch; nothing taken from other entries.

## Measurement

The verifier (v1.14.3) on our own machine, both runs at full budget. **It sampled `fast.cpp`, a CPU version of the same function,** because the JAX version is too slow without a GPU. `fast.cpp` reuses matrices between neighbouring configurations. `make_entry.py` compares the two on this state, on unrelated configurations and along a walk of 60 exchanges: log psi agrees to 3e-6 or better, and the sign exactly. The JAX version passes `logpsi-check`. It has not been scored itself.

| Run | Energy per site | Status |
|---|---:|---|
| seed 1, first sampler | -0.490967 ± 0.000045 | warn, qualified: True |
| seed 2, second sampler | -0.491000 ± 0.000041 | warn, qualified: True |
| **combined** | **-0.490985 ± 0.000030** | the runs differ by 0.5 sigma |

The listed variational value is -0.4871 ± 0.0001.

- Gates of seed 1 that did not pass cleanly: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0125); tails (Hill tail index 1.81 (sqrt-n 1.81, 0.1% 2.32); below 2: variance infinite, sigma unreliable).
- Gates of seed 2 that did not pass cleanly: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0322); tails (Hill tail index 2.06 (sqrt-n 2.06, 0.1% 3.09)); modes (high-log|psi| chains 0.045 at +1.17, weight 0.464).
- **Burn-in:** this version of the verifier runs 16 of its 4,096 burn-in sweeps ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and so did these runs. Our own sampler, with 360 sweeps of burn-in, gives -0.49095(14). Half of its chains start from random configurations.

## AI involvement

Claude (Anthropic) worked out the form in several sessions of one project, starting from a local-energy correction in its electron-gas work, wrote the code, and trained and measured the state. The account owner set the goals.
