# Stripe backflow with spin exchange on `Hubbard/rectangular-6x16_96_P_42_8`

On the 6×16 torus we pair 42 up and 42 down electrons in a stripe field. Summing two spin branches restores spin reversal and translation along the short axis. We initialized the gates and correlators from our Hubbard/square_64_P_28_8 state and fit a new rectangular pairing matrix. After 80 damped stochastic reconfiguration steps of 512 samples each, we fit 475 tangent and 720 filtered response coefficients on 8,192 configurations. The checkpoint stores 12,081 scalar values, including any fixed fields.

Run the [v1.14 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/c2c1d668ee3b74ff1e59b1379c51ae5e0b640daa) with double precision enabled and state `flax:qmbl/code/wave6_stripe_6x16_u8/model.py:build` using `hubbard96_6x16_42_8.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/42f87a1c19738c5e49640db2f111c439adabf276/qmbl/qmbl-wave6-2026-12-20.json) lists the SHA-256 digests of the model sources and checkpoint.

## Measurement

We obtained **-0.7578104801777956 ± 2.7515466018318858e-05 per site** by inverse-variance weighting two independent measurements of state `5e99feb3e0b643e2` (`agreement_sigmas = 1.305`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `hop 0.75 + site exchange 0.25, 64 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 1879.2 s. The largest error estimate came from integrated autocorrelation time.
- Seed 2 used `second sampler: hop (graph distance <= 2) 0.50 + site exchange 0.50, 128 chains`. After 256 burn-in steps it retained 131,072 samples in a run of 2932.6 s. The largest error estimate came from blocking.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

The result is 0.00369048 t/site below the Liu & Zhang propagator-backflow variational target (−0.754120 ± 0.000030). QMBL will independently remeasure the state.

Both scores qualified. Both seeds had tail warnings (Hill indices 2.36 and 2.79). Seed 2 also flagged log-amplitude split R-hat (1.0161) and possible modes (7.0% high-amplitude chains, weight 0.783). On the same checkpoint, an earlier separate CPU study failed its stationarity criteria even on the planned longer repeat. Stripe spin power at (3,7) had split R-hat 1.01132 (limit 1.01), and the doublon count shifted by −2.70 standard errors between halves (absolute limit 2.5). We excluded those development draws from the score. The quoted sampling error does not cover possible bias from incomplete mixing.

The archived `logpsi-check` passed on 64 configurations (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
