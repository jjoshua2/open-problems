---
item: X-refit-sc7-rs100-enhanced-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/sc_7_P_7_0_100
outcome: failed
evidence: official verifier reduced run
pr: none
---

Enhanced smooth refit of HEG3D/sc_7_P_7_0_100, listed variational -7746.55 uHa/e, no open PR. Claimed first (`98bbd48`) after grepping all 422 claim contents: ring-shares sc7 rs1/2/5/10 only, prior sc7 rs100 claims done, no open overlap. FAILED F-175/BACKLOG/OVERTAKEN/library INDEX text-searched; `library/lib.py` not run (cloned-content execution-risk), INDEX replicated, regeneration owed.

Form: 40-param SJB seeded from prior smooth candidate (params as data): Fourier shells |m|^2<=9 (was 6), dressing shells <=6 (was 3), capped crowding 7 widths Gaussian x (1-t^2)^3 smooth MIC cutoff, pair Jastrow exact like-spin cusp 1/4, site-Gaussian determinant mixing added but alpha trained to ~0 / frozen at 0 after inert-parameter explosion (logkappa/site_a saturated, NaN reweighting in first run, discarded). SR own sampler training only: banks plateau ~-7715..-7728 uHa/e, best reweighted candidate params2-r2 packaged; exported-state parity 4.9e-15.

**Verifier energy only:** official verifier (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged clone) `op_verify.py score --seed 1 --min-samples 8192` (reduced, disclosed): **-7717.24 +- 2.26 uHa/e**, 29.3 above listed (z_vs_record -12.98), status fail / qualified False. All physics gates pass (kinetic_paths 9.4e-09, kinetic_estimators, continuity, gradient, compression largest B 2.0, antisymmetry, twist, madelung). Sampling: rhat fail 1.0755 at reduced budget, ESS/modes/thermalisation warn. No second run, no submission — resolved above listed; only ~1.0 better than prior smooth verifier -7716.23+-2.20.

Retry only pair-amplitude/pair-motion or variance-controlled CI with per-determinant coefficients; extra shells/site mixing do not close the ~29 uHa/e gap. Workspace qmbl-refit-sc7rs100-enhanced-verifier-muse (train.log, train2.log, verifier-entry/, verifier-score1.json/log).
