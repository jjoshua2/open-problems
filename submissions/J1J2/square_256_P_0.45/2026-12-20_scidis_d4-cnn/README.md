# D4-equivariant Marshall-sign CNN on `J1J2/square_256_P_0.45`

A periodic residual CNN on the 16×16 square shares weights over D4 orbits, uses an even spin readout and fixes the Marshall sign. We trained at J2 = 0.45 for 1,600 stochastic reconfiguration steps with 2,048 samples per step on 64 chains. The checkpoint stores 1,380 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave1/spin.py:square` using `square256_j2_045.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/0d5a5884a8385e6699b47e127bedb723a60a3ddc/qmbl/qmbl-wave4a-wave5-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint.

## Measurement

We obtained **-0.5057794341132524 ± 2.1695048779870288e-05 per site** by inverse-variance weighting two independent measurements of state `dadf14ad3be33416` (`agreement_sigmas = 1.680`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `PT exchange J1+J2 bonds, 256 chains x 16 replicas`. After 4,096 burn-in steps it retained 65,536 samples in a run of 522.8 s. The largest error estimate came from chain means.
- Seed 2 used `second sampler: Metropolis exchange on the J1 and J2 bonds, 1024 chains, no tempering`. After 4,096 burn-in steps it retained 65,536 samples in a run of 185.0 s. The largest error estimate came from blocking.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

Both scores qualified. Both seeds flagged R-hat and possible modes. The maximum split R-hat values were 1.0140 and 1.0279. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
