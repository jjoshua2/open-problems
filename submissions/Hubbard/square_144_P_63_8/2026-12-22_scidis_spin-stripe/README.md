# Three-position spin-corrected stripe on `Hubbard/square_144_P_63_8`

We sum three adjacent stripe positions on the periodic 12 × 12 square lattice at U/t = 8 with 63 electrons of each spin. Each position includes both spin orders. A quadratic spin factor suppresses large staggered magnetization along the stripe axis. Translating the pair field while holding electron order fixed preserves the fermionic sign.

We trained our nonlinear anchor with 64 regularized stochastic reconfiguration updates of 512 samples each and refit its linear response on 16,384 configurations. We then imposed a six-row repeat, combined neighboring stripe positions and fitted the spin correction on development samples. The checkpoint contains 23,072 scalar values, including 677 orbital and 980 particle–hole response parameters and a frozen anchor. The source retains its Wave 7 development label. Wave 8 measured the chunked implementation.

## Reproduction

Download the [MIT archive](https://github.com/OleSpjeldnas/scidis-discoveries/releases/download/qmbl-wave8-hub144-u8-2026-12-22/square_144_P_63_8.zip) and [individual files](https://github.com/OleSpjeldnas/scidis-discoveries/releases/tag/qmbl-wave8-hub144-u8-2026-12-22). The [manifest](https://github.com/OleSpjeldnas/scidis-discoveries/blob/c7f55c13caa347a473e766a4559cc2aecfba3025/qmbl/qmbl-wave8-hub144-u8-2026-12-22.json) records SHA-256 digests. Use [op-verify v1.14.1](https://github.com/quantum-many-body-leaderboard/verifier/tree/9e6849c0638d764c1d3d62969756640047bfc997) with JAX 0.8.3, NetKet 3.22.4 and double precision. The state is `flax:qmbl/code/wave8_hub144_u8/model.py:build` in the pinned repository or `flax:model.py:build` inside the ZIP. Load `u8_63_v2.msgpack` with both variable collections. A separate CPU `logpsi-check` passed on 64 configurations against direct Flax evaluations with the checkpoint on the JAX device. The verifier used a child process with `QMBL_CHILD_SANDBOX=0`.

The A100 probe reported 97.03 µs per evaluation at batch 2,048. The 267.4 µs planning limit assumed eight hours for the second sampler with zero overhead. Both actual scores finished within QMBL’s four-hour limit per measurement. At batch 16,384, CPU XLA estimated 1.18 GiB of temporary storage with internal 256-row chunks.

## Measurement

Two independent measurements of state `e675149f5bcc0848` agreed within 0.0916σ. Each discarded 256 burn-in steps and retained 131,072 samples. The log includes both scores with host identifiers redacted and paths relative to the archive.

| Seed | Sampler | Energy ± sampling SE (t/site) | Wall time | Largest error estimate |
| --- | --- | --- | --- | --- |
| 1 | 64 chains, 75% hop and 25% site exchange | −0.75747383 ± 0.00003219 | 11109.7 s | Integrated autocorrelation |
| 2 | 128 chains, 50% hop (distance ≤ 2) and 50% site exchange | −0.75746954 ± 0.00003397 | 12824.4 s | Chain means |

The verifier took the largest standard error from integrated autocorrelation, blocking and chain means for each seed. Inverse-variance weighting gave **−0.75747180 ± 0.00002336 t/site**. The combined error is the inverse square root of the sum of inverse variances. The metadata names the estimator for the more heavily weighted first seed.

Both seeds qualified with warnings for tails and possible modes. Seed 1 had Hill index 2.68 and a high-log-amplitude chain fraction of 0.016 (weight 0.143). Seed 2 had Hill index 2.78 and a fraction of 0.070 (weight 0.624). Seed 2 also flagged split R-hat for log|ψ| (1.0113). The sampling errors exclude possible bias from incomplete mixing.

The energy is 0.00077180 t/site below the [Gu et al. MARCH value](https://doi.org/10.1038/s41467-026-74028-6) of −0.756700 t/site. The difference is 33.0 of our sampling standard errors. QMBL lists no uncertainty for the reference. QMBL will independently remeasure the state.

## AI involvement

Ole Spjeldnas directed the project. Gemini 4 Neon and GPT-6.3 Astra assisted with model development, diagnostics, Colab orchestration and submission using scidis scripts and Codex CLI.
