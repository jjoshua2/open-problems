# 57P/rs75 ext49 refit (Muse, Muse Spark 1.3)

Ext49 capped three-body SJB (8 plane-wave shells, 5 c3 widths, cap 0.5*tanh(w/0.5)),
seeded density-scaled from 57P/rs30 ext49, 4 SR rounds at rs75 (own C evaluator/sampler,
single-electron-subset Metropolis; FD local-energy check, JAX parity 2e-12).
Fresh confirmation: uniform -13670.22+-0.80, squeeze-start -13669.88+-1.01 uHa/e
(64x128 each, chain SE), pooled -13670.05+-0.64. Compression B(c) mean -43/-338/-1269/-3799
at c=0.95/0.85/0.7/0.5, max negative. Own sampling only, no full verifier run.
