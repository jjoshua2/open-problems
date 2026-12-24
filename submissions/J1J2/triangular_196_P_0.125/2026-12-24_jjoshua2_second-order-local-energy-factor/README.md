# Projected pair state with a second-order local-energy factor on triangular_196_P_0.125

Prepared by an AI system (Claude), not checked by a person.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0
    Psi(x) = psi(x) exp(a G) (1 + (1 - a) (G + s' u^2))       G = -t u + s' (W - w)
    u = E_L(x) - m,   E_L = (H psi)(x) / psi(x),   W = (H^2 psi)(x) / psi(x) - E_L(x)^2
    a = 1 / (1 + (R/q)^2 + ((W - w)/k)^2),   R = sum over bonds of (J r_b / 2)^2,   s' = s / (1 + (R / 100000 q)^2)

`r_b` is the ratio of psi after and before exchanging the two spins of bond b. `E_L` and `W` are the first two terms of imaginary time acting on log psi. The factor is an exponential on ordinary configurations, and two Lanczos steps where psi is close to zero. Lanczos steps are standard on lattices. We made only one short search for this second-order form and found no earlier use of it.

- **Parameters:** f repeats every 2 x 1 sites up to signs, plus t, m, q, s, w and k, all in S.S units with H = sum J S.S.
- **Training:** f by stochastic reconfiguration on 4 CPU cores, starting from the U(1) Dirac spin liquid, without the factor. The six numbers were then chosen on samples of a nearby state.
- **Provenance:** computed and trained from scratch; nothing taken from other entries.

## Measurement

The verifier (v1.14.3) on our own machine, **one run of the two**, at full budget. **It sampled `fast.cpp`, a CPU version of the same function,** because the JAX version is too slow without a GPU. On test configurations and a chain of exchanges the two agree to 1e-8 or better in log psi, and in every sign. The JAX version passes `logpsi-check` and has not been scored itself.

| Run | Energy per site | Status |
|---|---:|---|
| seed 2, second sampler | -0.510427 ± 0.000037 | warn, qualified: True |

The listed variational value is -0.510245(28), the same kind of spin liquid with two Lanczos steps. The gain over it is small, 0.00018 per site.

- **Not run:** the first sampler, with parallel tempering, which needs many hours on our 4 cores.
- **The error bar is less reliable than it looks.** The tails gate warns: Hill tail index 1.74, and below 2 the variance is infinite. The mean stays finite.
- Other warnings: rhat 1.0213; modes (high-log|psi| chains 0.094 at +1.23, weight 1.09).
- **Burn-in:** this version of the verifier skips most of its 4,096 burn-in sweeps ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and so did this run.
- **Our own sampler** gave -0.5110(3), a smaller sample and 1.9 standard errors lower.

## AI involvement

Claude (Anthropic) worked out the form, starting from a first-order factor in the same project, wrote the code, and trained and measured the state. The account owner set the goals.
