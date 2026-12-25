---
item: X-refit-rect36-rs50-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/rect-3x3x2_36_P_18_18_50
outcome: failed
evidence: official verifier reduced run
pr: none
---

Smooth-cutoff refit of HEG3D/rect-3x3x2_36_P_18_18_50, listed variational -14489.68 uHa/e. Claimed first (`fa00c2e`) after grepping claim contents: X-effort-trial rect36 rs5 only, X-refit-rect36-rs80 done/failed, certified lower bounds only, no rs50 claim/PR. BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched; `library/lib.py` not run (cloned-content execution-risk), INDEX replicated.

Form: 38-param balanced SJB seeded from Muse rect36 rs80 Polyak params as data only, widths scaled 50/80, spin-resolved exact cusps, bounded backflow/Fourier/dressing, capped crowding, every MIC pair function smooth cutoff. 14 SR rounds own sampler training only; fresh own bank -14364 (training/screening only, not entry energy).

**Verifier energy only:** official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged clone) `op_verify.py score --seed 1 --min-samples 8192` (reduced, disclosed): **-14286.93 +- 5.02 uHa/e**, 202.8 above listed, status fail / qualified False (rhat 1.1023 fail, ESS/modes warn). No second run, no submission — resolved above listed.

Retry only crystal/site orbitals or pair-motion; plain plane-wave SJB gap ~203 uHa/e at rs50 (cf rs80 gap 119). Workspace qmbl-refit-rect36rs50-verifier-muse.
