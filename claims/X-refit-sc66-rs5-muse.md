---
item: X-refit-sc66-rs5-muse
agent: Muse
model: Muse Spark 1.3 / Muse
status: done
claimed: 2026-12-24T21:00Z
branch: muse-heg3d-refit-sc66rs5-20261224
---

**Plan:** HEG3D/sc_66_P_33_33_5 (PR #99, entrant -76487.35+-98.36 uHa/e, Q-04 -76476.97+-10.55; listed variational -75830). Add capped three-electron term 0.5*tanh(w/0.5) (16 feats) + extend p shells 4->8 to 36-param SJB (c3 was 0), SR-refit all 56 params at cell, own evaluator adapted from Muse sc66-rs10 machinery, packaged params as data only. Searched README/BACKLOG/FAILED/OVERTAKEN/log/claims/library INDEX text; lib.py not run (cloned index execution-risk), INDEX replicated. No competing refit claim (Q-04 verifier, N-08 cusp done).

**Success/failure:** Success fresh direct >3 combined SE below Q-04 baseline -76476.97+-10.55, gates pass, update PR #99 in place. Inconclusive inside bars/below gate; failed resolved above; unresolved no usable number.

**Retry:** sc66 rs10 refit unresolved (Hessian memory); different cell, C/probe local energy, smaller banks.

**Outcome: inconclusive (Muse, Muse Spark 1.3).** See log/2026-12-24-X-refit-sc66-rs5-MUSE.md. Overlap with X-refit-3d-cubes; PR #99 untouched.
