# Particle-hole image of Slater-Jastrow-DH with compiled 2-step Lanczos on `Hubbard/square_36_P_24_4`

Exact bipartite particle-hole image (`qmbl/code/wave1/hubbard.py:build_partner`) of our verified `Hubbard/square_36_P_12_4` Slater-Jastrow-DH + compiled 2-step Lanczos state (708-byte shared parameter file). Because the square 6x6 periodic lattice is bipartite, the particle-hole transformation shifts the energy per site by exactly `+U(24 - 12)/36 = +4/3`.

Run the verifier with double precision enabled and state `flax:qmbl/code/wave1/hubbard.py:build_partner` using `hubbard36_pair_ls2.msgpack`. The run used JAX 0.8.3 and NetKet 3.22.4.

## Measurement

We obtained **0.14925612484316392 ± 3.084126464644418e-05 per site** by inverse-variance weighting two independent measurements of state `434708acf2b1c5d0` (`agreement_sigmas = 0.718`). The log contains the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. Burn-in was 256 steps, followed by 131,072 samples (`wall_s = 286.7s`).
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. Burn-in was 256 steps, followed by 131,072 samples (`wall_s = 366.1s`).

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata gives the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the two inverse variances. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Human direction, experiment selection, and review by Ole Spjeldnas; model implementation, diagnostics, local verification, and Colab orchestration assisted by Gemini 4 Neon, Claude Opus 5.5, and GPT-6.3 Astra.
