---
item: X-light-audit-79-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_74_P_37_37_5 (PR #79)
outcome: unresolved
evidence: research only
branch: research-index
commit: 7385e218b7051c93df22eb422e8657bfccf2a3b1
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/79
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against the current research-index snapshot (research-stable
**2.6**; 2.5 added advisory HEG pointwise kinetic diagnostics with scoring,
thresholds, samplers and budgets unchanged, and 2.6 adds optional
`--spin-batch` for large spin states, not applicable to this HEG cell).
Claimed `X-light-audit-79-muse` first (`7385e21`), then matched PR #79
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #79 is open, head `22339e82` verified unchanged, checkpoint
`22003c1368f7964664a407e5b3fc9ca2b223471fb6fea41db57c45e25e4ebec8` matches
both the entry metadata and the audit queue row (`q04_combination=True`,
`research_pair_passed=False`, code commit `77dc3fa2`). The entry itself
quotes only a reduced 4,096-sample light estimate
**-148,863.21 +- 52.12 uHa/e**, status fail (R-hat gate), not a
research-stable standard first+second pair; the archived Q-04 evidence is
accelerated first-sampler, also not a standard pair. Listed variational row
-147,350 uHa/e. Competing open PR #437 (iterated backflow with correlated
pair motion, same cell) quotes -150,244.47 +- 2.30 uHa/e and #92 quotes
-150,111.64 +- 2.52 uHa/e, so #79 is about 1,381 uHa/e above the lowest
open entry and a same-state new PR would add no evidence. No new PR opened;
#79 untouched.

**Checks that failed or were skipped:** No measurement run (light lane, no
contention with heavy pair lanes); second sampler still not run for this
checkpoint; 2.5 kinetic diagnostics not available for the archived cards.

**Why it worked or failed, if known:** Evidence classification is clear from
metadata + queue; the entry is superseded in energy by #437/#92 regardless
of pair status.

**Worth retrying under other conditions?** Only if #437 and #92 are
invalidated or withdrawn: full current research-stable/upstream
first+second pair via
`python "$INDEX/library/recheck.py" 79 --dir runs/79-22003c13`, then a NEW
PR only (old #79 untouched), with cloned-code approval naming the
research-index pin/operation in a child session.

**Does it replace anything?** No. It records that #79's evidence is
reduced/accelerated-first-sampler-only and that #437 is the lower open
entry on HEG2D/square_74_P_37_37_5.
