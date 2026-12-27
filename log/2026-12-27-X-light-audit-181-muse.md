---
item: X-light-audit-181-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_69_P_69_0_75 (PR #181)
outcome: unresolved
evidence: research only
branch: research-index
commit: 847ab9dec3be66c197f38189a9146219b2dba0dc
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/181
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6.2** snapshot (verifier `9d3ac17`),
paired with unchanged upstream QMBL v1.14.3 (`83528b6`). Claimed
`X-light-audit-181-muse` first (`847ab9d`), then matched PR #181
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #181 is **closed** (2026-12-25, unmerged), head `4c465d5`,
checkpoint `4cd6414c9fa871b929c5b6aa7f414b4e41eb4cec70aa3c484db487b2d65a9e4d`
matches entry metadata and audit queue (`research_pair_passed=False`,
capped-sjb). Entry energy **-13,464.19 +- 1.11 uHa/e** is own C sampler
only, disclosed "No full verifier run" -- not a research-stable standard
first+second pair and not an upstream score. Competing open #445 same cell
quotes **-13,491.12 +- 0.07 uHa/e**, ~26.9 uHa/e lower, so #181 is
superseded; a same-state new PR would add no evidence. No new PR; #181
untouched.

**Checks that failed or were skipped:** No measurement (light lane);
verifier pair never run for this checkpoint.

**Why it worked or failed, if known:** Evidence classification and
supersession clear from metadata + queue + competing entry.

**Worth retrying under other conditions?** Only if #445 is
invalidated/withdrawn: full current research-stable/upstream first+second
pair via `python "$INDEX/library/recheck.py" 181 --dir runs/181-4cd6414c`,
then NEW PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #181 evidence is own-sampler-only
and superseded by #445.
