---
item: X-refit-sc7-rs50-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/sc_7_P_7_0_50
outcome: failed
evidence: official verifier reduced runs
pr: none
---

Enhanced refit of HEG3D/sc_7_P_7_0_50, listed variational -14660.89 uHa/e (exact target about -14661.8). Claimed first (`8e23add`) after grepping all 417 claim contents: X-sc7-3d-records released, prior X-refit-sc7-rs50-muse done/failed (plain smooth SJB about -14601 own sampling), ring-shares rs1/2/5/10 only, no open claim/PR rs50. BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched; `library/lib.py` not run (cloned-content execution-risk), INDEX replicated.

Form: prior 30-param capped smooth SJB (params as data only) plus 111 K-conserving double-excitation determinants (virt shells m2=2,3,4) grouped into 5 symmetry-shell coefficients bounded 0.1*tanh(c/0.1). SR own sampler training only. First unbounded-coefficient run exploded local-energy sd to >1100 uHa/e and was killed/discarded. Bounded run: training banks reached -14677/-14675 (below exact target, sd 410-470) and fresh own-sampler banks -14661/-14650, crowded starts -14680/-14682 — own numbers training only, not entry energies, and clearly missing weight / variance-dominated.

**Verifier energy only:** official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged clone) `op_verify.py score --seed 1 --min-samples 8192` (reduced, disclosed): candidate **-14563.12 +- 4.85 uHa/e**, 97.8 above listed, status fail / qualified False (rhat 1.0777; physics gates pass incl kinetic_paths 1.6e-08). CI-coefficient scaling alpha 0.5: -14561.26 +- 5.1; alpha 0.25: -14581.71 +- 5.3, both fail/unqualified, above listed. No second run, no submission — resolved above listed.

Retry only with variance-controlled form (per-determinant coefficients with linear-method/Hessian step, larger held-out banks, ESS-gated selection) or pair-amplitude; grouped CI coefficient saturates and inflates variance. Workspace qmbl-refit-next3-verifier-muse (model_ci.py, train_ci2.log, eval_ci2.log, verifier-score1.json/log, verifier-a0.5/a0.25 logs).
