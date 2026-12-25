---
item: X-refit-sc14-rs100-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: medium
kind: refit
core_hours: 2
gain: none
date: 2026-12-25
system: HEG3D/sc_14_P_7_7_100
outcome: failed
evidence: official verifier reduced run
branch: muse-heg3d-sc14-rs100-verifier-20261225
pr: none
---

**What I tried:** Packaged prior own-sampler state sr100i_it8 (196-param beyond-modes SJB, smooth (r-rc)^3 MIC cutoff with vanishing 1st/2nd derivative at rc, periodic local terms, capped field; no bare exp(-r_MIC/W)) as standalone JAX verifier entry (parity vs own evaluator: sign match, max log|psi| diff 1.7e-13). Claimed first (288a837) after grepping all 409 claim contents via gh API: X-refit-sc14-rs100-muse and X-sc14-rs20-100-muse done, no open overlap; BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched, library/lib.py not run. PR407 not touched. An 8192-sample verifier run was killed by a runtime restart at 43 min with no output; rerun reduced at 4096 samples, disclosed.

**Result (verifier energy only):** official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged clone) `op_verify.py score --seed 1 --min-samples 4096`: **-7725.43 +- 1.48 uHa/e**, 4.81 above listed variational -7730.24 (z=-3.24 vs record), status fail, qualified False, wall 2833 s. No second run, no submission.

**Checks:** All physics gates pass, incl kinetic_paths (largest rel diff 1.19e-07, mean gap 3.37e-11), kinetic_estimators, continuity, gradient, compression (largest B 5.45), antisymmetry, twist, madelung. Sampling gates: rhat fail (max split R-hat 1.2364 at reduced budget), ESS warn (bulk 912), modes warn (high-log|psi| chains 0.102, weight 1.05); chains/sigma_agreement/thermalisation/tails/acceptance pass.

**Why it failed / retry:** State is ~5 uHa/e above listed by verifier (own sampler had it 2.59 above; own number not used for any entry). Fresh-bank SR had plateaued (predicted gains 0.13-0.25 uHa/e/iter, bank energies fluctuating -7722..-7729 from slow-mode mixing), so plain SR refit cannot credibly close the ~9 uHa/e needed for >3 SE below listed at reduced sigma. Verifier cost is also prohibitive for this form: 2833 s for 4096 samples (burn-in alone 1288 s), full budget would exceed the 8 h cap. Retry only with a stronger AND faster form (e.g. site/crystal orbitals, pair-motion/amplitude, pruned bispectrum), not plain SR rounds.

Workspace qmbl-refit-sc14rs100-verifier-muse (verifier-entry/, verifier-score1.json/log/progress, claim.md, claim_grep.json).
