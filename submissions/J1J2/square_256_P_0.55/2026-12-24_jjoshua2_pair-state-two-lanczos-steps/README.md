# Projected pair state with two exact Lanczos steps on square_256_P_0.55

Prepared by an AI system (Claude), not checked by a person.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0
    Psi(x) = psi(x) (1 - t u + s (W - w + u^2))
    u = E_L(x) - m,   E_L = (H psi)(x) / psi(x),   W = (H^2 psi)(x) / psi(x) - E_L(x)^2

- **psi** is a singlet of electron pairs with one spin per site. f depends only on the displacement of the two sites, with antiperiodic boundary signs in both directions, with f(r) = f(-r). It starts from d-wave pairs with a d_xy part, the gapless spin liquid of [Hu and others](https://arxiv.org/abs/1304.2630). Every f(r) is then trained freely, 128 numbers in all.
- **The factor** is a quadratic polynomial in H acting on psi, that is, two Lanczos steps. All pairs of bonds are summed exactly, as traces of matrices, so one amplitude needs one matrix inverse and a few products. Two Lanczos steps on this kind of state are standard (Hu and others did them on 10 x 10). `state.py` holds a more general form with an exponential, which k = 1e-9 switches off.
- **Training:** f by stochastic reconfiguration on CPU, without the factor. t and s from a 3 x 3 eigenvalue problem on samples of a nearby state.
- **Provenance:** computed and trained from scratch; nothing taken from other entries.

## Measurement

The verifier (v1.14.3) on our own machine, **one run of the two**, at full budget. **It sampled `fast.cpp`, a CPU version of the same function,** because the JAX version is too slow without a GPU. On test configurations and a chain of exchanges the two agree to 1e-6 or better in log psi, and in every sign. The JAX version passes `logpsi-check` and has not been scored itself.

| Run | Energy per site | Status |
|---|---:|---|
| seed 2, second sampler | -0.485786 ± 0.000061 | warn, qualified: True |

The listed variational value is -0.48565 (Liang and others, a network). **This run is only 2.2 of its own error bars lower, and rare large samples make that error bar unreliable.** Our own sampler gave -0.48602(9), but on the samples that chose t and s, so it is not an independent check.

- **Not run:** the first sampler, with parallel tempering, which needs many hours on our 4 cores.
- **Gates that did not pass cleanly:** rhat: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0220; tails: Hill tail index 1.60 (sqrt-n 1.60, 0.1% 2.04); below 2: variance infinite, sigma unreliable; modes: high-log|psi| chains 0.161 at +1.34, weight 2.34.
- **Burn-in:** this version of the verifier skips most of its 4,096 burn-in sweeps ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and so did this run.
- **Our own sampler** gave -0.48602(9), from the samples that chose t and s.

## AI involvement

Claude (Anthropic) chose the state, wrote the code, and trained and measured it. The account owner set the goals.
