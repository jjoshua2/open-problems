---
item: X-light-audit-130-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_26_P_13_13_5 (PR #130)
outcome: unresolved
evidence: research only
branch: research-index
commit: d8e4933998725b234c041e7cc128a7669986544b
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/130
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`), paired with unchanged upstream QMBL v1.14.3. Claimed
`X-light-audit-130-muse` first (`d8e4933`), then matched PR #130
head/metadata/log against `audit/followup/queue.csv` and searched open PRs
on the same instance.

**Result:** PR #130 is open, head `a8e2288`, sole open entry on the cell.
Current checkpoint `5c6baf44...` differs from the queue's flagged
`eb0aa7ef...` (queue row `superseded=True`, `q04_combination=True`,
`research_pair_passed=False`): the entry was replaced in place 2026-12-25
with an iterated-backflow pair-motion state quoting
**-0.15018270 +- 0.00000375 Ha/e**, below listed patunz -0.1494863(29).
Evidence is two 65,536-sample runs with verifier sampler/gates/statistics
but own faster local-energy/log-psi code (compared on 64 configs);
unmodified `score` not run, no second sampler — **not** a 2.6.2 standard
first+second pair or upstream score.

**Decision:** No new PR opened; #130 untouched. Unlike superseded-cell
audits, this is a good full-pair candidate (sole open, ~696 uHa/e below
listed): full 2.6.2 research pair + `--upstream pair` first+second for
checkpoint `5c6baf44`, then NEW PR only, with cloned-code approval naming
pin/operation.

**Outcome:** unresolved — not measured by a standard pair yet; no usable
new number from this audit.
