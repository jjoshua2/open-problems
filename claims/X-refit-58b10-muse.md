---
item: X-refit-58b10-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T10:12Z
branch: muse-heg2d-refit-58b10-20261224
---

**Plan:** Target-cell refit of PR #76 (HEG2D square_58_P_29_29_10, Grok transferred patunz SJB + explicit three-body Jastrow, -85253.78 +- 15.37 uHa/e own light estimate; listed -85000.0). Cap each electron's quadratic three-electron exponent (0.5*tanh(w/0.5)), refit all parameters by SR/linear method on direct samples, fresh direct confirmation. Searched FAILED/OVERTAKEN/BACKLOG/library INDEX first (crowding F-148/F-152, refit-frozen-entries; no 58b10 attempt found); library/lib.py not run (cloned index execution-risk), INDEX text search replicated, pushes via GitHub API.

**Success:** fresh direct gain >3 SE and >1 uHa/e vs packaged weights re-measured identically, compression/crowded-start/export gates pass, then update PR #76 in place (own submission, Grok origin + Muse refit disclosed). **Inconclusive:** measured gain inside error bars, PR untouched. **Unresolved:** blocked before sampling. **Failed:** resolved negative only.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-148 crowding cap is the difference: capped per-electron exponent, refitted at target.

**2026-12-24:** done, helped. PR #76 updated in place, CI validate pass. See [the log](../log/2026-12-24-X-refit-58b10-MUSE.md).
