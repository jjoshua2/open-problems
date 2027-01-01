# Shell-dressed two-step Lanczos doublet on `J1J2/triangular_100_P_0.125`

We subtract two rotated Gutzwiller-projected Slater products on the 10×10 torus. The 43 terms include the state and its first two shifted Hamiltonian powers, their products with 12 spin-correlation shells, three commutators and a second-neighbor term. We selected the basis by four-fold validation with whole chains and refit the regularized projected eigenproblem (ridge 0.5) on 4,096 development configurations from 48 Wave 4 chains. The score uses fresh samples. The checkpoint stores 20,145 scalar values, including any fixed fields.

Run the [v1.14.1 verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/9e6849c0638d764c1d3d62969756640047bfc997) with double precision enabled and state `flax:qmbl/code/wave7_tri100/model.py:build` using `tri100_w7.msgpack`. We used JAX 0.8.3 and NetKet 3.22.4. The [release manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/d26c848eb4cb4602d82f84e533480582a2601ae1/qmbl/qmbl-wave7-2026-12-21.json) lists the SHA-256 digests of the model sources and checkpoint. We used chunk sizes of 4,096 on both seeds. At batch 4,096 the A100 median was 3.37 µs/evaluation over five calls (ceiling 15.81 µs).

Download the [MIT archive](https://github.com/OleSpjeldnas/scidis-discoveries/releases/download/qmbl-wave7-2026-12-21/triangular_100_P_0.125.zip) and [release](https://github.com/OleSpjeldnas/scidis-discoveries/releases/tag/qmbl-wave7-2026-12-21) for the standalone model and both score files.

## Measurement

We obtained **-0.510976167162181 ± 1.671491768221365e-05 per site** by inverse-variance weighting two independent measurements of state `c037762c24d4fdd9` (`agreement_sigmas = 0.129`). The log preserves the archived verifier output with local paths normalized and host identifiers redacted.

- Seed 1 used `PT exchange J1+J2 bonds, 256 chains x 16 replicas`. After 4,096 burn-in steps it retained 65,536 samples in a run of 1450.2 s. The largest error estimate came from integrated autocorrelation time.
- Seed 2 used `second sampler: Metropolis exchange on the J1 and J2 bonds, 1024 chains, no tempering`. After 4,096 burn-in steps it retained 65,536 samples in a run of 548.3 s. The largest error estimate came from chain means.

For each seed the verifier took the maximum standard error from integrated autocorrelation time, blocking and chain means. The metadata names the estimator for the more heavily weighted seed. The combined standard error is the inverse square root of the sum of the inverse variances.

This is 14.63σ below the Iqbal et al. variational value (PRB 2016, −0.510721 ± 0.000005), combining errors in quadrature. Their extrapolated estimate (−0.511950 ± 0.000080) remains lower. QMBL will independently remeasure the state.

Both scores qualified. Both seeds flagged tails (Hill indices 2.51 and 2.48). Seed 2 also flagged log-amplitude split R-hat (1.0189) and possible modes (1.5% high-amplitude chains, weight 0.143). The reported sampling error excludes possible bias from incomplete mixing.

A separate CPU `logpsi-check` passed on 64 configurations against direct Flax evaluations with the checkpoint arrays placed on the JAX device (`QMBL_CHILD_SANDBOX=0`).

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission through scidis scripts and Codex CLI.
