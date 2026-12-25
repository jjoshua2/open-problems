---
item: X-refit-sc7-rs100-smooth-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/sc_7_P_7_0_100
outcome: failed
evidence: official verifier reduced run
---

Smooth-cutoff refit after MIC audit invalidated PR #402. Claimed first (`b73cc79`), grepped claim contents (ring-shares rs1,2,5,10 only; prior sc7 rs100 done/invalid), BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched, `library/lib.py` not run.

Form: 30-param SJB seeded from #402 theta data only, capped crowding Gaussian x `(1-t^2)^3` smooth MIC cutoff (all MIC functions vanishing derivative at boundary). 14 SR rounds own sampler training only: smooth seed -7687, banks plateau ~-7717..-7726 uHa/e; best candidate r10.

**Verifier energy only:** official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged clone) `op_verify.py score --seed 1 --min-samples 8192` (reduced budget, disclosed): **-7716.23 +- 2.20 uHa/e**, 30.3 above listed variational -7746.55, status fail / not qualified (rhat 1.0777 fail at reduced budget, ESS warn; all physics gates pass incl kinetic_paths gap 3.1e-10, kinetic_estimators, compression largest B 1.87). No second run, no submission — resolved above listed.

Retry only stronger form (site/crystal orbitals, pair-motion/amplitude), not plain smooth SJB SR; gap ~30 uHa/e.
Workspace qmbl-refit-next-verifier-muse (fit.log, verifier-score1.json/log, verifier-entry/).
