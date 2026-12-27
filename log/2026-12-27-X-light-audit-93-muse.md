---
item: X-light-audit-93-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_42_P_21_21_10 (PR #93)
outcome: unresolved
evidence: research only
branch: research-index
commit: aae9273cf0b03d3985d98d2995c866539a8318d7
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/93
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(`jjoshua2/verifier 9d3ac17`, paired with unchanged upstream QMBL v1.14.3).
Claimed `X-light-audit-93-muse` first (`aae9273`), then matched PR #93
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #93 is open, head `906aade`. The audit-queue row is for a
superseded checkpoint `a44a899c...` (`superseded=True`,
`q04_combination=True`, `research_pair_passed=False`, capped-flow); the live
entry no longer carries that state. Current metadata checkpoint is
`429ec77e0123606727102b21c5e39c2e87845b825002720d275d67bb94995141`,
energy **-0.08576363 +- 0.00000110 Ha/e**, from two full-budget runs of
verifier v1.14.3 code: first sampler seed 4213
-0.08576264 +- 0.00000154 and second sampler seed 4214
-0.08576468 +- 0.00000158, both warn/qualified (R-hat and Hill tail index
below 2), agreement 0.9 sigma, combination verified/claim_ready. Two
disclosed replacements mean this is **not** an unmodified upstream score
and not a 2.6.2 standard pair: local energy from own hand-written forward
Laplacian (checked vs verifier to ~8e-15 Ha on 64 samples/run) and sampler
log|psi| from a compiled copy (checked to 1e-11 on 64 configs). PR body is
stale (describes the earlier transferred-SJB state at -0.085525); metadata/
README/log carry the iterated-backflow state. Competing open #346 on the
same instance quotes -0.08578257 +- 0.00000087 Ha/e, about 19 uHa/e lower,
so a same-state new PR for #93 would add no evidence. No new PR; #93
untouched.

**Checks that failed or were skipped:** No measurement (light lane);
unmodified-scorer pair for checkpoint `429ec77e` not run.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; queue checkpoint superseded, live state has first+second
evidence with disclosed evaluator replacements, and a lower competing
entry is open.

**Worth retrying under other conditions?** Only if #346 is
invalidated/withdrawn: full current research-stable/upstream first+second
pair for checkpoint `429ec77e`, then NEW PR only, with cloned-code approval
naming the pin/operation.

**Does it replace anything?** No. Records that the #93 queue row is
superseded and the live entry's evidence class.
