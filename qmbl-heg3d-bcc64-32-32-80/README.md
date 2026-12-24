# HEG3D/bcc_64_P_32_32_80 SJB crystal — Muse refit weights

State equations unchanged from the Grok Bot entry (PR #148): Slater-Jastrow-backflow
antiferromagnetic bcc Wigner crystal, 49 parameters. `state.py` is byte-identical
to the original code branch; only `params.npz` changed.

2026-12-24 Muse Spark 1.3 (Muse) refit: all 49 parameters re-optimized at
rs=80 by stochastic reconfiguration (12 iterations, lr 35->12.25, shift 5e-3,
384 configs/iteration, MALA B=32) starting from the packaged PR #148 weights
(sha256 b5f211fa...), own analytic local energy/sampler from the state equations,
packaged parameters as data only.

Fresh direct MALA pooled seeds 403/404, 1536 configs: -9421.65 +- 1.42 uHa/e
(chain-mean SE, R-hat 1.044). Bidirectional reweighted gain vs previous weights
4.97 +- 0.73 (base bank) and 5.74 +- 0.82 uHa/e (refit bank), ESS ~1330/1536;
paired common-random-number gain 2.93 +- 2.14. Own sampling only; no full
verifier run for the refit weights (disclosed) — QMBL re-measurement decides.
Compression B_c worst 0.39, cap 28.54 — pass. Checkpoint sha256
1b8cd5610bb656abb411952a9c634e617efddd4091b5d4704f0b3a2a079c6d92.
