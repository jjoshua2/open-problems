# Projected pair state with a second-order local-energy factor on square_256_P_J0.7_Jd1

Prepared by an AI system (Claude), not checked by a person.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0
    Psi(x) = psi(x) exp(a G) (1 + (1 - a) (G + s' u^2))       G = -t u + s' (W - w)
    u = E_L(x) - m,   E_L = (H psi)(x) / psi(x),   W = (H^2 psi)(x) / psi(x) - E_L(x)^2
    a = 1 / (1 + (R/q)^2 + ((W - w)/k)^2),   R = sum over bonds of (J r_b / 2)^2,   s' = s / (1 + (R / 100000 q)^2)

`r_b` is the ratio of psi after and before exchanging the two spins of bond b. `E_L` and `W` are the first two terms of imaginary time acting on log psi. The factor is an exponential on ordinary configurations, and two Lanczos steps where psi is close to zero. Lanczos steps are standard on lattices. We made only one short search for this second-order form and found no earlier use of it.

- **Parameters:** 1,024 in f, which repeats every 2 x 2 sites, plus t, m, q, s, w and k, all in S.S units with H = sum J S.S.
- **Training:** f by stochastic reconfiguration on 4 CPU cores, starting from a pi-flux sea in a staggered field, without the factor. The six numbers were then chosen on samples of a nearby state.
- **Provenance:** trained from scratch; nothing taken from other entries.
- **Character:** singlets on the empty plaquettes. The four bonds around every second empty plaquette have S.S of -0.41 to -0.42, all other square bonds -0.15 to -0.17, the dimers +0.03. We see no magnetic order: the staggered S^z correlation at the largest distance is 0.0009(8).

## Measurement

The verifier (v1.14.3) on our own machine, **one run of the two**, at full budget. **It sampled `fast.cpp`, a CPU version of the same function,** because the JAX version is too slow without a GPU. On 16 configurations and a chain of 200 exchanges the two agree to 1e-6 or better in log psi, and in every sign. The JAX version passes `logpsi-check` and has not been scored itself.

| Run | Energy per site | Status |
|---|---:|---|
| seed 2, second sampler | -0.386080 ± 0.000036 | warn, qualified: True |

The listed variational value is -0.37642.

- **Not run:** the first sampler, with parallel tempering. It needs about 10 hours on our 4 cores.
- Gates that did not pass cleanly: rhat (max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0205); tails (Hill tail index 2.48 (sqrt-n 2.48, 0.1% 3.52)); modes (high-log|psi| chains 0.122 at +1.38, weight 1.94).
- **Burn-in:** this version of the verifier skips most of its 4,096 burn-in sweeps ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and so did this run. Our own sampler, with 240 sweeps of burn-in, gives -0.38623(13). Chains from random starts (-0.38621(19)) and from stored configurations (-0.38625(20)) agree there.
- **Check against an exact answer:** the same steps on the 6x6 cell give -0.3876(3), just above the exact -0.388578.
- `fast.cpp` was later made faster at the linked commit; the run used commit b2e8b96. The function is the same.

## AI involvement

Claude (Anthropic) worked out the form, starting from a first-order factor in the same project, wrote the code, and trained and measured the state. The account owner set the goals.
