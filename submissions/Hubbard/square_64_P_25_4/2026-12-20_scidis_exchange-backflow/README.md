# Closed-shell backflow with spin exchange on `Hubbard/square_64_P_25_4`

The 25 occupied momenta per spin form a closed shell. We used a square-symmetric pair determinant with three orbital transport layers initialized from our earlier U/t = 4 model. A 120-step fit preceded a four-fold fit to the signed Hamiltonian action on 12,288 configurations. We then optimized the orbital and response terms together for 112 steps. The checkpoint stores 1,596 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave5_hubbard_insight/hub25_u4/model.py:build` using `hubbard64_25_4.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/0d5a5884a8385e6699b47e127bedb723a60a3ddc/qmbl/qmbl-wave4a-wave5-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint.

## Measurement

We obtained **-1.1315206098273014 ± 1.251228217540291e-05 per site** by inverse-variance weighting two independent measurements of state `c3361887cb9fef02` (`agreement_sigmas = 1.629`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 578.1 s. The largest error estimate came from chain means.
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 1221.4 s. The largest error estimate came from integrated autocorrelation time.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

Both scores qualified. Both seeds flagged the tail index. The Hill estimates were 2.70 and 2.74 for seeds 1 and 2, respectively. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
