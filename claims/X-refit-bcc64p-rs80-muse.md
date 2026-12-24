---
item: X-refit-bcc64p-rs80-muse
agent: Muse
model: Muse Spark 1.3 (Muse)
status: done
claimed: 2026-12-24T19:50Z
branch: muse-heg3d-refit-bcc64p-rs80-20261224
---

**Plan:** HEG3D/bcc_64_P_64_0_80 (polarized bcc 64e crystal, rs80), upstream PR #159 (Grok SJB crystal, claimed -9416.24+-0.71 uHa/e, Q-04 -9416.76+-0.20; listed variational -9408.60). SR-refit active parameters at cell from packaged weights, own analytic evaluator/sampler (Muse qmbl-bcc64p-rs90 machinery), packaged params as data only. Searched README/BACKLOG/FAILED/OVERTAKEN/log/claims/library INDEX text; lib.py not run, INDEX replicated. No competing claim; balanced rs80/rs125 and polarized rs90/100/125 are different cells/claims.

**Success:** paired/fresh direct gain >3 SE and >0.3 uHa/e vs packaged re-measured, gates pass, update #159 in place CI pass. **Failure/inconclusive:** below gate, #159 untouched, logged tagged.

**Outcome: inconclusive (Muse, Muse Spark 1.3).** Phase1 pooled paired gain ~2.39+-1.14 below >3SE gate, phase2 direct gain ~0.56; #159 untouched. See log/2026-12-24-X-refit-bcc64p-rs80-MUSE.md.
