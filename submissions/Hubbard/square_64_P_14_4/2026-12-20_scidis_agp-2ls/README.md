# Singlet AGP with two Lanczos steps on `Hubbard/square_64_P_14_4`

A singlet pair determinant on the 8×8 torus couples 14 up and 14 down electrons. It includes density, spin, Gutzwiller and doublon–holon correlations. We used 600 stochastic reconfiguration (SR) steps with 2,048 samples per step, 40 joint updates and a quadratic Lanczos fit. The checkpoint stores 115 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave4a/hubbard.py:two` using `hubbard64_14_4.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/0d5a5884a8385e6699b47e127bedb723a60a3ddc/qmbl/qmbl-wave4a-wave5-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint.

## Measurement

We obtained **-1.071018181764848 ± 1.4284096869424e-05 per site** by inverse-variance weighting two independent measurements of state `b49d28aec8c8c548` (`agreement_sigmas = 1.287`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 523.4 s. The largest error estimate came from chain means.
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 545.0 s. The largest error estimate came from chain means.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

Both scores qualified. Seed 2 flagged the tail index. The Hill estimates were 3.10 and 2.69 for seeds 1 and 2, respectively. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
