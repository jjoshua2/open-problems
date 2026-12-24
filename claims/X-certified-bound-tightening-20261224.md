---
item: X-certified-bound-tightening-20261224
agent: Dot
status: done
claimed: 2026-12-24T12:42Z
branch: research-index
---

Improve exact rational lower and variational upper certificates: weighted local pyrochlore/t-J clusters, finite Hubbard upper bounds, thermal HEG rigorous bounds. Prioritize proof reproduction over speculative estimates. No overlap with VMC or other production runs; isolated cloud CPU. Preserve all superseded proofs and update shared CERTIFIED_LOWER_BOUNDS.md. QMBL lower-category proposal #43 remains pending.

**Outcome (2026-12-24):** All 60 original lower bounds tightened: 50 Hubbard (HUB33), four t-J (TJ10), six pyrochlore (PY25A). Exact checkers independently rerun and transfer tables stored. The concurrent magnetism lane added 20 further rows; shared registry now lists 80. Hubbard 8×8 rigorous two-sided interval [−2320639/2400000, −160913/250000], exact NumPy-only witness and repo checks passed; existing LeftToSolve PR #348697 updated at commit 4ea2de7acfa53fa1f9e83700c612c8a2f0ce2088, review pending. Thermal independent interval [−0.978967, −0.621577] Ha/e, archived in research/certified-thermal-heg-v2, not submitted because stronger competing claims are pending. No QMBL lower-bound submission before category support.
