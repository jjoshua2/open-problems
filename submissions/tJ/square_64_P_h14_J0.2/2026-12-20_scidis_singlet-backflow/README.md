# Projected singlet backflow with spin exchange on `tJ/square_64_P_h14_J0.2`

The 8×8 t-J state has 25 up and 25 down electrons, 14 holes and no double occupancy. We adapted the closed-shell Hubbard/square_64_P_25_4 architecture to a projected singlet determinant with a signed, filtered spin response. We used damped stochastic reconfiguration on 64 chains with 512 configurations per step, first for 128 nonlinear updates and then for 96 joint updates. The checkpoint stores 738 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave5_tj64_h14/model.py:build` using `tj64_h14_j02.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/0d5a5884a8385e6699b47e127bedb723a60a3ddc/qmbl/qmbl-wave4a-wave5-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint.

## Measurement

We obtained **-0.6917087460187626 ± 2.4510922222338145e-05 per site** by inverse-variance weighting two independent measurements of state `b332462e764b0187` (`agreement_sigmas = 0.416`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `bond exchange 0.75 + site exchange 0.25, 64 chains (t-J, no double occupancy)`. After 256 burn-in steps it retained 131,072 samples in a run of 841.2 s. The largest error estimate came from integrated autocorrelation time.
- Seed 2 used `second sampler: bond 0.50 + site exchange 0.50, 128 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 1995.0 s. The largest error estimate came from blocking.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

Both scores qualified. Both seeds flagged the tail index. The Hill estimates were 2.79 and 2.69 for seeds 1 and 2, respectively. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
