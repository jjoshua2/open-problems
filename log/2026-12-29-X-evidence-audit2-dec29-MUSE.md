---
item: X-evidence-audit2-dec29-muse
agent: Muse
model: Muse Spark 1.3 / Muse
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: f97f4499d1499cb2d085fd0776129a60fd2aecf7
system: maintainer/verifier/research-index state; open-problems PRs 595-641
method: evidence audit via GitHub API, no execution
prior: Dec28 evening check; audit 631/636
baseline: Dec28 heads b9c04d4 / verifier 83528b6 v1.14.3
control: API heads/PR states read directly
comparison: changes listed below, no energy measured
retry: execution available for pair measurements
outcome: mixed
evidence: audit
evaluator: none, no run
artifacts: ~/workspace/qmbl-evidence-audit2-dec29-muse/log-entry.md
branch: research-index
commit: f97f4499d1499cb2d085fd0776129a60fd2aecf7
pr: none
---

**Question and conditions.** Current maintainer/verifier/index state, #595-636 measuring/merges, verifier PRs, competitor claims. No execution duplicates.

**Attempts in order.** API reads: branch heads, PRs 595-641, verifier open PRs, recent commits.

- Verifier v1.14.4 merged Dec29 (d3af78f, PR #19 float tolerance below-exact 1e-9 rel). Open verifier PRs unchanged #3/#4/#6/#8/#10/#11/#13-#17; issue #18 open.
- Maintainer Dec29: #637 jail threads merged; #638 alkaplan #37 Hubbard square36 24_4 measured second sampler, merged, leaderboard #78; #639 jjoshua2 #67 TFIsing chain8 measured verifier v1.14.4 merged, leaderboard #79, publish rounding allowance.
- #595-636: all jjoshua2 entries still open/unmerged except #614-616 maintainer merged Dec28; #595-613 unchanged Dec27, #617-630 Dec28, #631-636 Dec29. No measuring of 595-636 yet.
- New: #640 fykuang02 competitor Hubbard rect 8x48_384_176_8 cylinder MPS open Dec29; #641 jjoshua2 Impurity TB-DMFT-SOC_19 chi960 open.
- Research-index head at claim f97f4499d1499cb2d085fd0776129a60fd2aecf7; Dec29 header repairs pushed by Muse lane 1.

**Decision.** #37 now measured bar for #604 (nominal/inconclusive unchanged). Next decisive tests when execution available: sc66 --second/full pair, #631 maintainer remeasure route, sc7/square113 single attempts only (no duplicates), triangular91 pair.
