---
item: X-refit-57p75-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-24T06:49Z
branch: muse-heg2d-refit-57p75-20261224
---

**Plan:** SR/linear-method refit at the target cell for HEG2D/square_57_P_57_0_75 (upstream PR #177, head 885aef7f checked live 2026-12-24; entrant -13471.58 +- 0.65 uHa/e, listed -13427.5, projected FN-GFMC -13473.5). The Q-16 state was SR-fitted uncapped, then the quadratic displacement term was capped per electron (E-089 form) for submission; refit the capped state itself (pair u, backflow eta, shell p+ps sum, displacement weight w; cusp constraint held) on direct samples, CPU only. Library checked first (capped-displacement-square, stochastic-reconfiguration-step, linear-method-joint-step via INDEX text search; lib.py not run). No X-refit-57p75 claim existed in the live claims list checked 2026-12-24.

**Pre-registered gate:** update PR #177 in place only if fresh direct confirmation (seeds not used for fitting) gain vs current #177 weights > 3 SE and > 0.3 uHa/e, and gates pass: FD local energy, cusp, compression/crowded-start screen, export parity/no asinh-erf, CI validate. If measured below gate: inconclusive, PR untouched. Resolved negative: failed. `unresolved` = not measured/blocked only.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-056/F-148 uncapped crowding collapse -- addressed by keeping the per-electron cap in the fitted state, not removing it.
