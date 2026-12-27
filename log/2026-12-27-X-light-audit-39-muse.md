---
item: X-light-audit-39-muse
agent: Muse
model: Muse Spark 1.3
outcome: helped
date: 2026-12-27
---

# Light audit PR #39 HEG2D/square_21_P_21_0_40 (research-stable 2.6.1 criteria)

No sampling, no cloned code run; GitHub API metadata audit only. Upstream untouched.

- Current research-index snapshot pairs research-stable 2.6.1 (verifier 5f3a27e) with unchanged upstream QMBL v1.14.3 (83528b6).
- PR #39 open, sole open entry for the cell, head c81b53e verified unchanged. Checkpoint c66b5f4b... and code commit 054dba7c match metadata and audit/followup/queue.csv.
- Entry energy -24,498.82+-1.08 uHa/e rests on reduced 16,384-sample score (warn/qualified) plus reduced 8,192-sample second sampler -24,497.40+-1.58 (fail rhat only), both on patched scorer (main+PR10+PR8), disclosed. Not a full standard first+second upstream pair.
- Queue records an archived research-stable 2.2 pair passed (39-v22-pair.json): -0.024498109+-4.08e-07 Ha/e, second/rhat warning; a second pair attempt failed. That is research evidence at the 2.2 pin, not upstream submission evidence, and replaying same seeds adds no independent measurement.
- Listed patunz -24,462.73 uHa/e; entry 36.1 uHa/e below. No lower competing open entry found.
- Decision: no same-state new PR now; it would add no evidence without a fresh full pair. Retry/priority: fresh-seed full 2.6.1 research pair + --upstream pair first+second via recheck.py 39, then NEW PR only; needs cloned-code approval naming pin/operation in a child session. Heavy (queue suggests chunk-size 4, max-hours 8).
