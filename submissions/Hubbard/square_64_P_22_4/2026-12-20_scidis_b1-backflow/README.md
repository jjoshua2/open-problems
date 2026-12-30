# B1-projected backflow with spin exchange on `Hubbard/square_64_P_22_4`

For 22 up and 22 down electrons, we subtract the amplitudes of two pair determinants related by axis exchange. The diagonal correlators and three propagation gates were initialized from our Hubbard/square_64_P_28_4 state. We used 112 damped stochastic reconfiguration updates on 64 chains with eight samples per chain per step, then fit 542 coefficients using four folds of chains. The checkpoint stores 1,326 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave5_hubbard_insight/hub22_u4/model.py:build` using `hubbard64_22_4.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/0d5a5884a8385e6699b47e127bedb723a60a3ddc/qmbl/qmbl-wave4a-wave5-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint.

## Measurement

We obtained **-1.1858080656276633 ± 7.4408378379090314e-06 per site** by inverse-variance weighting two independent measurements of state `dde862d6533fd644` (`agreement_sigmas = 0.081`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 656.8 s. The largest error estimate came from chain means.
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 1201.1 s. The largest error estimate came from chain means.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

Both scores qualified. Both seeds flagged the tail index. The Hill estimates were 2.85 and 2.51 for seeds 1 and 2, respectively. The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
