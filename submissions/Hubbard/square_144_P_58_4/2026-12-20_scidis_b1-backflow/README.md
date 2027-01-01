# B1-projected backflow with spin exchange on `Hubbard/square_144_P_58_4`

On the 12×12 torus we fill 57 core modes per spin and place one pair in a fourfold shell. We subtract two determinants related by axis exchange to project onto B₁. Our Hubbard/square_100_P_40_4 checkpoint supplied the initial gates and correlators for three orbital transport layers. We used 32 damped stochastic reconfiguration steps of 384 samples each, then fit 292 orbital derivatives and 560 filtered spin responses on 4,096 configurations with four folds of chains. The checkpoint stores 1,996 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave6_hub144_u4/model.py:build` using `hubbard144_58_4.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/42f87a1c19738c5e49640db2f111c439adabf276/qmbl/qmbl-wave6-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint. For the 144-site model we recommend `--chunk-size 2048` to limit peak memory.

## Measurement

We obtained **-1.1076481523660562 ± 9.985942078553619e-06 per site** by inverse-variance weighting two independent measurements of state `b65c167232a4587b` (`agreement_sigmas = 0.248`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 3639.5 s. The largest error estimate came from blocking.
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 4106.7 s. The largest error estimate came from chain means.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

The result is 0.00154815 t/site below Liang’s tensor-backflow variational target (−1.1061). That target has no quoted uncertainty. The projected CP-AFQMC estimate (−1.10912 ± 0.00003) remains lower. QMBL will independently remeasure the state.

Both scores qualified. Seed 2 had a tail warning (Hill index 2.79). Seed 1 passed all gates.

The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
