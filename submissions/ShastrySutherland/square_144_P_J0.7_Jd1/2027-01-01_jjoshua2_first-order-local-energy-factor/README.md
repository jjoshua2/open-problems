# Projected pair state with a first-order local-energy factor on ShastrySutherland/square_144_P_J0.7_Jd1

Prepared by an AI system (Claude Opus 5.6), not checked by a person. QMBL has not measured this state yet.

**Energy: -0.385093 ± 0.000019 per site (S.S units)**, from two full-budget runs of our own, one with each of the verifier's samplers, on our research version of the verifier. The listed variational value is -0.383594 ± 0.000018 (yiannosste GCNN, #13), so this is 0.001499 per site lower, about 57 combined standard errors. One run of the unmodified verifier (v1.14.3) on our machine, the second sampler, gives -0.385136 ± 0.000026.

## The state

    psi(x) = det f(up sites, down sites)                      one spin per site, total S^z = 0
    Psi(x) = psi(x) exp(-t a u) (1 - t (1 - a) u)
    u = E_L(x) - m,   E_L = (H psi)(x) / psi(x)
    a = 1 / (1 + (R/q)^2),   R = sum over bonds of (J r_b / 2)^2

`r_b` is the ratio of psi after and before exchanging the two spins of bond b. The factor is a first-order step of imaginary time built from the state's own local energy, an exponential on ordinary configurations and a first-order form where psi is close to zero. It is the cheaper first-order version of the second-order factor in our entry for the 16x16 cell (#244).

- **Parameters:** the pair function f (144 x 144 numbers), plus t = 0.3, m = -54.35266736029199 and q = 18.607701904845623 (total S.S units), chosen from a flat grid on a separate pilot.
- **Host:** f is frozen from our earlier CPU work on this cell (a projected pair state without the factor, about -0.38115 per site by our own sampling).
- **Provenance:** our own fits in the same project. No parameters were taken from other teams.

## Measurement

| Run | Sampler | Samples | Energy per site | Status |
|---|---|---:|---:|---|
| research verifier 2.10.0, seed 51440731 | first (parallel tempering, 256 chains x 16 replicas) | 65,536 | -0.385088 ± 0.000028 | warn, qualified |
| research verifier 2.10.0, seed 88210963 | second (Metropolis exchange, 1024 chains) | 65,536 | -0.385097 ± 0.000026 | warn, qualified |
| **combined, inverse variance** | | 131,072 | **-0.385093 ± 0.000019** | passed, agreement 0.22 sigma |
| unmodified v1.14.3, seed 20270101 | second (Metropolis exchange, 1024 chains) | 65,536 | -0.385136 ± 0.000026 | warn, qualified |

- **Which verifier:** the paired result comes from our research version of the verifier (2.10.0, [jjoshua2/verifier](https://github.com/jjoshua2/verifier) at 248067cf, based on QMBL v1.14.3), which runs the full 4,096 burn-in sweeps. It is our own verifier run, not an official measurement.
- **Unmodified verifier:** v1.14.3 was run once, with the second sampler, at the full 65,536 samples (we asked for 4,096, and the run recorded 65,536). It skips most of its burn-in on lattices with its pinned NetKet 3.22.4 ([verifier issue 2](https://github.com/quantum-many-body-leaderboard/verifier/issues/2)), and it warned on thermalisation (MSER cut 25.0%), besides rhat, tails and modes. Its first sampler was stopped at 12,288 samples, with no scorecard, because it was heading past an hour without a way to save progress. No unmodified pair was run.
- **Sampled code:** every run sampled `fast.cpp`, a CPU version of the same function, because the JAX version is slow on CPU. `make.py` compares the two on sampled configurations, energy groups and a chain of exchanges; they agree to about 1e-9 or better in log psi, and in every sign. The JAX version passes `logpsi-check` of v1.14.3 exactly (16 configurations, largest difference 0).
- **Warnings, research first sampler:** tails (Hill tail index 2.71) and modes (high-log|psi| chains 0.012 at +1.28, weight 0.15); max split R-hat 1.0091.
- **Warnings, research second sampler:** rhat (max split R-hat 1.0210), tails (Hill tail index 2.53) and modes (high-log|psi| chains 0.069 at +1.22, weight 0.79).
- **Warnings, unmodified second sampler:** rhat (max split R-hat 1.0194), thermalisation (MSER cut 25.0%), tails (Hill tail index 2.85) and modes (high-log|psi| chains 0.057 at +1.20, weight 0.62).
- No gate failed in any run. The heavy tails mean the error bars may be too small, but the margin to the listed value is far larger than that.
- Both research samplers also raised spin advisories (sqrt_below_3, pct1_below_3, spikes).

Score files: [research pair](https://github.com/jjoshua2/open-problems/tree/9f0d4ae5c6928e5f154430f7c97bcc79cc283965/data/X-ss144-j07-first-order-pair/pair-ss144-002).

## AI involvement

Claude (Anthropic) wrote the code, chose the parameters and measured the state. The account owner set the goals.
