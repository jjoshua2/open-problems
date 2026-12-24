# Slater-Jastrow-backflow antiferromagnetic bcc Wigner crystal on HEG3D/bcc_64_P_32_32_100

Prepared by AI systems (Grok Bot for the original rs=80/90 crystal state; Muse Spark for the rs=100 transfer and first optimization; Muse Spark 1.3, Muse harness, for the 2026-12-24 refit below), not checked by a person.

Energy `-0.00767940 +- 0.69e-06` Ha per electron (`-7679.40 +- 0.69 uHa/e`), from fresh direct MCMC (MALA, 1536 sampled configurations pooled over seeds [403, 404], chain-mean standard error). This is our own estimate, not a full verifier score; no full verifier run was made for the refit weights, and QMBL re-measures the state on receipt - that re-measurement decides the entry.

Against the listed variational benchmark (Azadi & Drummond 2022 VMC SJ, antiferromagnetic bcc crystal, `-7671.29 +- 0.08 uHa/e`), this estimate is lower by `8.11 uHa/e`. It remains above the listed FN-DMC projected value (`-7697.4 uHa/e`), as a variational estimate should.

## Update 2026-12-24: SR refit of all 49 parameters (Muse)

The previous weights in this entry (`-7676.79 +- 1.09 uHa/e` claimed; Q-04 full-check `-7676.39 +- 0.14 uHa/e`) were re-optimized at rs=100 by stochastic reconfiguration (21 iterations, direct MALA samples, own analytic local energy validated by finite differences and an exact Madelung constant). Fresh confirmation: refit `-7679.40 +- 0.69 uHa/e` (seeds 403/404) vs previous weights re-measured identically at `-7676.52 +- 0.90 uHa/e` (seeds 401/402); paired common-random-number chains give a gain of `2.81 +- 0.68 uHa/e`. Gates: compression screen worst B -0.038 (cap 28.54, pass), crowded tight-start and squeeze-start evaluations consistent, cusp slopes exact by construction, wrap/exchange invariance ~6e-14, JAX-vs-analytic log|psi| parity 4.5e-13. Export is the same `state.py` (no erf/asinh) with a new `.npz` checkpoint only.

## State and provenance

Same 49-parameter Slater-Jastrow-backflow bcc Wigner crystal state as the rs=80/90 entries (periodic Gaussians on the 64 bcc sites, antiferromagnetic spin assignment, backflow, one-body crystal-field Jastrow, two-body Jastrow with pair plane-wave terms, C^2 radial cutoffs at the bcc Wigner-Seitz inscribed sphere).

Code: https://github.com/jjoshua2/open-problems/tree/muse-heg3d-refit-bcc64b-rs100-20261224/qmbl-heg3d-bcc64-32-32-100 (`state.py` sha256 `76b0b75fe0e366d53e041027ecedcd44cc9e77201eeaa6159bad6261a2987ab4`, unchanged); checkpoint `params.npz` sha256 `3e1ae6e8e7ec0bd1e589f3a357785f922a56edfd8798b3475e2bc77b8fdf8150`.
