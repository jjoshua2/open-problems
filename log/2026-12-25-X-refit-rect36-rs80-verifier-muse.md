---
item: X-refit-rect36-rs80-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/rect-3x3x2_36_P_18_18_80
outcome: failed
evidence: official verifier reduced run
pr: none
---

Smooth-cutoff refit of HEG3D/rect-3x3x2_36_P_18_18_80, listed variational -9456.20 uHa/e. Claimed first (`f2a9183`) after grepping claim contents: X-effort-trial covers rect36 rs5 only, X-heg-rect36-certified is lower bounds, no claim/PR rs80. BACKLOG/FAILED/OVERTAKEN/UNTRIED/library INDEX text-searched; `library/lib.py` not run (cloned-content execution-risk), INDEX replicated.

Form: 38-param balanced SJB, two 18e plane-wave determinants (open shell: 18th orbital in degenerate shell), spin-resolved pair Jastrow exact cusps like 1/4 unlike 1/2, bounded backflow/Fourier/dressing, capped crowding 0.5*tanh(w/0.5), every MIC pair function x `(1-(r/Lc)^2)^2` smooth cutoff. 12+17 SR rounds own sampler training only, banks plateau ~-9370 uHa/e.

**Verifier energy only:** official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged clone) `op_verify.py score --seed 1 --min-samples 8192` (reduced, disclosed): **-9337.53 +- 2.97 uHa/e**, 118.7 above listed, status fail / qualified False (rhat 1.1596, ESS/modes warn; all physics gates pass incl kinetic_paths 1.05e-04, compression largest B 5.49, madelung exact). No second run, no submission — resolved above listed.

Retry only crystal/site orbitals or pair-motion; plain plane-wave SJB gap ~119 uHa/e at rs80. Workspace qmbl-refit-rect36rs80-verifier-muse.
