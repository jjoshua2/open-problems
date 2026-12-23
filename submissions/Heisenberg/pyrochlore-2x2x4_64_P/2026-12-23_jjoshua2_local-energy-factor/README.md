# Projected pair state with a local-energy factor on pyrochlore-2x2x4_64_P

Prepared by an AI system (Claude), not checked by a person.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0, f symmetric
    Psi(x) = psi(x) exp(-t a u) (1 - t (1 - a) u)
    u = E_L(x) - m,  E_L = (H psi)(x) / psi(x),  a = 1 / (1 + (R/q)^2),  R = sum over bonds of (J r_b / 2)^2

`r_b` is the ratio of psi after and before exchanging the two spins of bond b. The factor is one step of imaginary time built from the state's own local energy. It is an exponential on ordinary configurations, and a Lanczos step where psi is close to zero. The exponential of the local energy is known from the electron gas, where it is used to derive new terms, and Lanczos steps are standard on lattices. We found no earlier use of this combination as a state, after a short search.

- **Parameters:** 144 in f, plus t = 0.2368, m = -30.7443 and q = 20.4837 (m in total S.S units).
- **Training:** stochastic reconfiguration from random starts on 4 CPU cores, first f alone and then f, t, m and q together. This is seed 0 of two.
- **Provenance:** trained from scratch; nothing taken from other entries.
- **Character:** a separate check in the same project finds a strong valence-bond crystal: on one kind of tetrahedron two opposite bonds have S.S of about -0.55, and inversion and rotation symmetry are broken.

## Measurement

The verifier (v1.14.3) on our own machine, both runs at full budget. **It sampled `fast.cpp`, a CPU version of the same function,** because the JAX version is too slow without a GPU. `fast.cpp` reuses matrices between neighbouring configurations, and `test_fast.py` compares it with a plain CPU version, `state.cpp`: log psi agrees to 4e-7 or better on the cells we tried, and the sign exactly. `state.cpp` and the JAX version agree to 4e-13 on the 16 configurations in `configs.npz`, and the JAX version passes `logpsi-check`. The JAX version itself has not been scored.

| Run | Energy per site | Status |
|---|---:|---|
| seed 1, first sampler | -0.496541 ± 0.000051 | warn, qualified: True |
| seed 2, second sampler | -0.496513 ± 0.000053 | warn, qualified: True |
| **combined** | **-0.496527 ± 0.000037** | the runs differ by 0.4 sigma |

The listed variational value is -0.4924 ± 0.0002.

- Gates of seed 1 that did not pass cleanly: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0104); tails (Hill tail index 2.34 (sqrt-n 2.34, 0.1% 2.77)).
- Gates of seed 2 that did not pass cleanly: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0241); tails (Hill tail index 2.26 (sqrt-n 2.26, 0.1% 3.07)); modes (high-log|psi| chains 0.009 at +1.08, weight 0.0765).
- **Burn-in:** this version of the verifier runs 16 of its 4,096 burn-in sweeps ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and so did these runs. Our own sampler, with 400 sweeps of burn-in, gives -0.49651(3). Chains from random starts and from stored configurations agree there.

## AI involvement

Claude (Anthropic) worked out the form, starting from a local-energy correction in the same project's electron-gas work, wrote the code, and trained and measured the state. The account owner set the goals.
