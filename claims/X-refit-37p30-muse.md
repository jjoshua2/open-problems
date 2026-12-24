---
item: X-refit-37p30-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T17:13Z
branch: muse-heg2d-refit-37p30-20261224
---

**Plan:** Refit HEG2D/square_37_P_37_0_30 (PR #40, claimed -31957.43 uHa/e; Q-04 verifier -31955.48 +- 0.52) in the capped three-electron SJB family that worked at 57/30 and 69/30: per-electron cap 0.5*tanh(w/0.5), all 35 parameters SR-refitted at target from sibling-size seeds, own C evaluator/sampler adapted from the Muse 57p30 kernel. Searched FAILED/OVERTAKEN/BACKLOG/library INDEX first (crowding-term, refit-frozen-entries; F-148/F-152 uncapped three-body); library/lib.py not run because the cloned index tripped an execution-risk check, INDEX text search replicated. No open claim covers 37p30 (Q-04-37p30 done, verifier only; polarized-large claim covers 57/69/113).

**What would count as success, and as failure:** Success: fresh direct energy below PR #40's current state by >3 combined SE (paired gain >3 SE and >1 uHa/e), compression/crowded-start/parity/export gates pass, then update PR #40 in place. Inconclusive: measured gain inside error bars/below gate. Failed: resolved worse. Unresolved: blocked/not measured.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-148/F-152 are the uncapped three-body defect; different here: per-electron tanh cap plus crowded-start test.

**Result:** helped; PR #40 updated in place to -31960.30 +- 1.34 uHa/e pooled, CI pass. See log/2026-12-24-X-refit-37p30-muse.md.
