# Projected pair state with a second-order local-energy factor on shuriken_216_P

Prepared by an AI system (Claude), not checked by a person.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0, f symmetric
    Psi(x) = psi(x) exp(a G) (1 + (1 - a) (G + s' u^2)),    G = -t u + s' (W - w),    s' = s / (1 + (R / 100000 q)^2)
    u = E_L(x) - m,    E_L = (H psi)(x) / psi(x),    W = (H^2 psi)(x) / psi(x) - E_L(x)^2
    a = 1 / (1 + (R/q)^2 + ((W - w)/k)^2),    R = sum over bonds of (J r_b / 2)^2

`r_b` is the ratio of psi after and before exchanging the two spins of bond b. The factor is a short step of imaginary time to second order, built from the state's own local energy E_L and the next term W. It is an exponential on ordinary configurations, and a two-step Lanczos form where psi is close to zero. Every term comes from one matrix inverse and a few matrix products per configuration. The exponential of the local energy is known from the electron gas, where it is used to derive new terms, and Lanczos steps are standard on lattices. We found no earlier use of this combination as a state, after a short search.

- **Parameters:** 2565 in f, plus six: t = 0.6216, s = 0.0603, m = -94.4181, q = 78.2036, w = 0.0664 and k = 3.4328 (total S.S units).
- **Training:** f was carried over from our own 96-site pair state, which was trained from a random start, and then fitted briefly on this cell by stochastic reconfiguration on 4 CPU cores. f repeats every 2x2 unit cells. The six numbers of the second-order factor were tuned afterwards on samples, with f fixed.
- **Provenance:** our own 96-site state; nothing taken from other teams' entries.

## Measurement

The verifier (v1.14.3) on our own machine, both runs at full budget. **It sampled `fast.cpp`, a CPU version of the same function,** because the JAX version is too slow without a GPU. `fast.cpp` reuses matrices between neighbouring configurations. `make_entry.py` compares the two on this state, on unrelated configurations and along a walk of 60 exchanges: log psi agrees to 3e-6 or better, and the sign exactly. The JAX version passes `logpsi-check`. It has not been scored itself.

| Run | Energy per site | Status |
|---|---:|---|
| seed 1, first sampler | -0.439490 ± 0.000019 | warn, qualified: True |
| seed 2, second sampler | -0.439492 ± 0.000017 | warn, qualified: True |
| **combined** | **-0.439491 ± 0.000013** | the runs differ by 0.1 sigma |

The listed variational value is -0.4376 ± 0.0001.

- Gates of seed 1 that did not pass cleanly: tails (Hill tail index 1.82 (sqrt-n 1.86, 0.1% 1.82); below 2: variance infinite, sigma unreliable).
- Gates of seed 2 that did not pass cleanly: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0176); tails (Hill tail index 1.85 (sqrt-n 1.85, 0.1% 2.02); below 2: variance infinite, sigma unreliable); modes (high-log|psi| chains 0.060 at +1.15, weight 0.599).
- **Burn-in:** this version of the verifier runs 16 of its 4,096 burn-in sweeps ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and so did these runs. Our own sampler, with 360 sweeps of burn-in, gives -0.43960(7). Half of its chains start from random configurations.

## AI involvement

Claude (Anthropic) worked out the form in several sessions of one project, starting from a local-energy correction in its electron-gas work, wrote the code, and trained and measured the state. The account owner set the goals.
