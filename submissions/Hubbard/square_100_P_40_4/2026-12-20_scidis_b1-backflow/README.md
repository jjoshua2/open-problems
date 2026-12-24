# B1-projected backflow with spin exchange on `Hubbard/square_100_P_40_4`

On the 10×10 torus, each spin fills three of four modes above the 37-mode core. We subtract amplitudes with exchanged axes and initialize local fields and gates from our Hubbard/square_64_P_25_4 checkpoint. We trained the nonlinear state for 80 steps on 64 chains with eight samples per chain per step, then fit 685 orbital and response coefficients on 8,192 configurations in four folds. The checkpoint stores 1,635 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave5_hubbard_insight/hub100_u4/model.py:build` using `hubbard100_40_4.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/0d5a5884a8385e6699b47e127bedb723a60a3ddc/qmbl/qmbl-wave4a-wave5-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint.

## Measurement

We obtained **-1.1126053470156383 ± 1.18769551451569e-05 per site** by inverse-variance weighting two independent measurements of state `03c9203d88c69b48` (`agreement_sigmas = 0.384`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 1933.6 s. The largest error estimate came from chain means.
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 3098.4 s. The largest error estimate came from chain means.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

Both scores qualified. Both seeds flagged the tail index. The Hill estimates were 2.55 and 2.76 for seeds 1 and 2, respectively. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
