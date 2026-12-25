---
item: X-refit-sc14-rs100-enhanced-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/sc_14_P_7_7_100
outcome: failed
evidence: prior official verifier reduced run + training screens (no new verifier run justified)
pr: none
---

Enhanced refit of HEG3D/sc_14_P_7_7_100, listed variational -7730.24 uHa/e, no open PR. Claimed first (`05616fd`) after grepping all claim contents in research-index checkout: prior sc14 rs100 claims done, no open overlap. BACKLOG/FAILED/OVERTAKEN/UNTRIED text-searched; `library/lib.py` not run (cloned-content execution-risk), INDEX text replicated, regeneration owed.

Seed: prior 196-param beyond-modes state (params as data), official verifier reduced 4096-sample energy -7725.43+-1.48 uHa/e, 4.81 above listed, physics gates pass (X-refit-sc14-rs100-verifier-muse). Added 24 smooth extra parameters: spin-resolved capped crowding (4 widths, Gaussian x (1-t^2)^3 MIC cutoff, per-electron 0.5*tanh(u/0.5)), spin-resolved pair Gaussians with same cutoff, extra Fourier power shells 4-11. Own-code float64 JAX local energy matched C evaluator mean diff -0.10 uHa/e on 64 configs. SR on archived banks (own sampler training/screening only, no entry energy): first-step reweighted screen gain 0.012 uHa/e, second step screen gain 0.014, extra norm growing with no resolved gain; Polyak/iterate reweighting ESS 0.027, unusable. Extra terms are saturated in this form and cannot credibly close the 4.81 uHa/e verifier gap.

No new verifier run (candidate not materially different; prior reduced run took 2833 s for 4096 samples), no submission. Retry only pair-amplitude/pair-motion or site/crystal-orbital form with a faster evaluator, not crowding/power-shell additions. Workspace qmbl-refit-next-verifier2-muse (model.py, bank_train.py/log, claim.md).
