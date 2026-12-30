---
item: X-evidence-audit-dec30-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: 5d2aa2b2b23e658a7e6d5bac013c3b3c8f47887d
system: evidence-audit-dec30-maintainer-verifier-pr595-659
method: GitHub API evidence audit, no execution
prior: Dec29 evidence audits
baseline: Dec29 verifier v1.14.4 d3af78f, open-problems queue
control: API state checked 2026-12-30T17:55Z
comparison: maintainer merges 655/658 verified 11 records; 595-654/656-657/659 still open unmeasured except maintainer PRs
retry: re-audit after maintainer measuring batch or verifier PR20 merge
outcome: mixed
evidence: audit
evaluator: none, API only
artifacts: workspace/qmbl-evidence-audit-dec30-muse/log-entry.md
branch: research-index
commit: 502ec751b445024bbff8b918ba802d8b0845309e
pr: none
---

**Question and conditions.** Refresh maintainer/verifier/research-index, PR595-659, verifier PR20. No execution, no duplicate sc7/square113.

**Attempts in order.** API checks: open-problems PR list, verifier PR list/main, leaderboard main, research-index head 5d2aa2b, PR20 body, PR658 body, PR626 comment.

**Decision.** Wins: #655 merged Dec29 (44/333/495), #658 merged Dec30 01:55Z (49/328-332/454/456, agreement 0.44-1.63 sigma, record yes), leaderboard imported #81. Still open/unmeasured: 595-613,617-636,640-654,656-657,659 (660 new Dec30). #626 comment Dec30: original score not supported, no improvement established. Verifier main v1.14.4 d3af78f; PR20 v1.14.5 tilted square OPEN MERGEABLE head 7302f5e, adds square288/40/38, explicitly refuses Hubbard/square_50_P_21_8 and Heisenberg/square_50_P. Our verifier PRs unchanged, 8/11 conflicting. Blocker: maintainer measuring queue; execution blocked lanes remain unresolved.
