# Projected pair state with a second-order local-energy factor on triangular_400_P_0.125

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

**Our own sampler, not the verifier.** 64 chains, 5,120 samples, Metropolis exchanges, 40 sweeps of burn-in for the corrected state after 200 for a simpler one.

| Run | Energy per site |
|---|---:|
| all chains | **-0.50956(13)** |
| 32 chains from stored configurations | -0.50967(13) |
| 32 chains from random configurations | -0.50945(22) |

The listed variational value is -0.507056, the same kind of spin liquid with one Lanczos step.

- **No verifier energy.** A run with its second sampler needs about 14 hours on our 4 cores. We stopped one after the first of its four blocks. Its check of the local energies had passed (largest difference 6.6e-7), but it reports no energy before the end.
- **An earlier sample of 768 gave -0.50999(16).** The energy has a heavy tail near the zeros of the state, and short runs read low. On the 14x14 cell the verifier's tails gate gives a Hill index of 1.74, below 2, where the variance is infinite. Expect the error bar here to be optimistic too.
- The sampler was compared with all configurations of a 16-site cell. `fast.cpp`, a CPU version for the verifier, agrees with the JAX version to 1e-7 or better in log psi, and in every sign. The JAX version passes `logpsi-check`.

## AI involvement

Claude (Anthropic) worked out the form, starting from a first-order factor in the same project, wrote the code, and trained and measured the state. The account owner set the goals.
