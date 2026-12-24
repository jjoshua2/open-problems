---
item: X-refit-26b10-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T11:30Z
branch: muse-heg2d-refit-26b10-20261224
---

**Plan:** Target-cell refit of PR #45 (HEG2D square_26_P_13_13_10, Grok patunz SJB unchanged + 15 blind three-body coefficients fitted by reweighting, claimed -85416.3 +- 22 uHa/e; listed patunz -85336.25). Cap each electron's quadratic three-electron exponent (0.5*tanh(w/0.5)), add spin-resolved three-body features + spin plane-wave term + extra widths, refit all parameters by SR on direct samples, fresh direct confirmation. Searched FAILED/OVERTAKEN/BACKLOG/library INDEX first (F-148/F-152 crowding, refit-frozen-entries; Q-04-26b10 done, X-c02-26-rs10 angular inconclusive, no full refit found); library/lib.py not run, INDEX text search replicated, pushes via GitHub API.

**Success:** fresh direct/paired gain >3 SE and >1 uHa/e vs packaged weights re-measured identically, compression/crowded-start/export gates pass, then update PR #45 in place (own submission, Grok/patunz origin + Muse refit disclosed). **Inconclusive:** measured gain inside error bars, PR untouched. **Unresolved:** blocked before sampling. **Failed:** resolved negative only.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-148/F-152 crowding: capped per-electron exponent, refitted at target.

**2026-12-24:** done, helped. PR #45 updated in place, CI pass. See log/2026-12-24-X-refit-26b10-MUSE.md.
