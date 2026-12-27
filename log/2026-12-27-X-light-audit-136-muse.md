---
item: X-light-audit-136-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_69_P_69_0_5 (PR #136)
outcome: unresolved
evidence: research only
branch: research-index
commit: 18075910558d3c768ed508b8254bbe03892b61e9
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/136
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against the current research-index snapshot (research-stable
**2.6**, verifier `40143287`, paired with unchanged upstream QMBL v1.14.3
`83528b6`; 2.5 added advisory HEG pointwise kinetic diagnostics, 2.6 adds
optional `--spin-batch` for large spin states, not applicable to this HEG
cell). Claimed `X-light-audit-136-muse` first (`1807591`), then matched
PR #136 head/metadata against `audit/followup/queue.csv` and searched open
PRs on the same instance.

**Result:** PR #136 is open, head `3734dff9` verified unchanged, checkpoint
`1da5eaecf75c553d3c6d9eb9f3234f2de4f82d9a9d0ab658426b94828fb815d3` matches
both the entry metadata and the audit queue row (`q04_combination=True`,
`research_pair_passed=False`, superseded=False). The entry itself quotes
only the original 4,096-sample v1.11 light estimate
**-144,298.2 +- 16.4 uHa/e** (status fail, R-hat warn/fail disclosed);
the later Q-04 evidence is two accelerated first-sampler runs, second
sampler not run -- **not** a research-stable standard first+second pair.
Listed variational row -143,100.0 +- 50.0 uHa/e. Competing open PR #442
(iterated backflow, same cell) quotes -144,391.3 +- 1.4 uHa/e, about
93.1 uHa/e lower, so a same-state new PR for #136 would add no evidence.
No new PR opened; #136 untouched.

**Checks that failed or were skipped:** No measurement run (light lane, no
contention with heavy pair lanes); second sampler still not run for this
checkpoint; 2.5 kinetic diagnostics not available for the archived Q-04
cards.

**Why it worked or failed, if known:** Evidence classification is clear from
metadata + queue; the entry is superseded in energy by #442 regardless of
pair status.

**Worth retrying under other conditions?** Only if #442 is invalidated or
withdrawn: full current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 136 --dir runs/136-1da5eaec`, then a
NEW PR only (old #136 untouched), with cloned-code approval naming the
research-index pin/operation in a child session.

**Does it replace anything?** No. It records that #136's evidence is
accelerated-first-sampler-only (entry quotes the older light estimate) and
that #442 is the lower open entry on HEG2D/square_69_P_69_0_5.
