---
item: X-refit-21p10-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-24
branch: muse-heg2d-refit-21p10-ext49-20261224
---

**Plan:** HEG2D/square_21_P_21_0_10 (own PR #249, refitted 35-param capped SJB -85413.58+-4.41 uHa/e, listed -85387.7). Extension refit: 8 plane-wave shells + 5 three-body widths (49 params, cap 0.5*tanh(w/0.5)), seeded exactly from packaged 35-param state as data (zero new shells/widths), own C kernel adapted from sibling Muse ext49 kernel equations, SR rounds on direct samples, fresh direct confirmation. Searched FAILED/OVERTAKEN/BACKLOG/claims + library INDEX text; library/lib.py not run (cloned-code execution-risk), INDEX text search replicated.
**Gate:** update own PR #249 in place only if fresh direct beats -85413.58 by >3 combined SE (paired gain also reported) and compression/crowded/parity gates pass; otherwise log inconclusive/failed, PR untouched.
