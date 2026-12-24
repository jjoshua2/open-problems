---
item: X-refit-26b5-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T11:55Z
branch: muse-heg2d-refit-26b5-20261224
---

**Plan:** Target-cell refit of PR #130 (HEG2D square_26_P_13_13_5, Grok patunz SJB + spin-resolved three-body, only 2 Joint-SR iterations, claimed -149662.4 +- 50.2 uHa/e). Cap each electron's quadratic three-electron exponent (0.5*tanh(w/0.5)), add spin plane-wave term + extra three-body widths (0.8, 4.5 rs), refit all 130 parameters by SR on direct samples, fresh direct confirmation. Searched FAILED/OVERTAKEN/BACKLOG/library INDEX first (F-148/F-152 crowding, refit-frozen-entries; no 26b5 refit found); library/lib.py not run, INDEX text search replicated, pushes via GitHub API. Evaluator/sampler own code adapted from sibling Muse 58b10 kernel equations; packaged params as data only.

**Success:** fresh direct/paired gain >3 SE and >1 uHa/e vs packaged weights re-measured identically, compression/crowded-start/export gates pass, then update PR #130 in place (own submission, Grok/patunz origin + Muse refit disclosed). **Inconclusive:** measured gain inside error bars, PR untouched. **Unresolved:** blocked before sampling. **Failed:** resolved negative only.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-148/F-152 crowding: capped per-electron exponent, refitted at target.

**2026-12-24:** done, helped. See [the log](../log/2026-12-24-X-refit-26b5-MUSE.md). PR #130 updated in place, CI validate pass.
