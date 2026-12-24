---
item: X-refit-58b30-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-24T08:50Z
branch: muse-heg2d-refit-58b30-20261224
---

**Plan:** N-07-style target-cell refit of PR #74 (HEG2D square_58_P_29_29_30, transferred patunz SJB + three-body, -31842.2 +- 5.2 uHa/e; listed -31654.5). Cap each electron's quadratic three-electron exponent (0.5*tanh(w/0.5)), refit all parameters by SR/linear method on direct samples, fresh direct confirmation. RESULTS.md notes a half-strength patch state at -31877.6 +- 4.1 not entered (C-01); this lane refits at target rather than entering that patch blind. Library searched by INDEX text (crowding-term, refit-frozen-entries); cloned index tripped execution-risk check, so library/lib.py not run and cloned code read as text/API only, evaluator reimplemented.

**Success:** fresh direct gain >3 SE and >1 uHa/e vs packaged weights re-measured identically, compression/crowded-start/export gates pass, then update PR #74 in place (own submission, Muse disclosure). **Failure/inconclusive:** gain inside error bars = inconclusive (measured), PR untouched; blocked before sampling = unresolved. Not failed unless resolved negative.
