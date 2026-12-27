---
item: X-light-audit-141-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_114_P_57_57_30 (PR #141)
outcome: unresolved
evidence: research only
branch: research-index
commit: 1baa6437ccce590e86cc24472479fa1a5717f8af
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/141
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(`jjoshua2/verifier 9d3ac17`, paired with unchanged upstream QMBL v1.14.3).
Claimed `X-light-audit-141-muse` first (`1baa643`), then matched PR #141
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance.

**Result:** PR #141 is open, head `5a0db15`, checkpoint
`33a26b5e2973650e1c41486118fb7b71e8261d9e6ffb68b7df0642cc0231d081` matches
entry metadata and audit queue (`q04_combination=True`,
`research_pair_passed=False`, also_reported_by=538, category crowding-backflow).
#141 entry energy **-31,893.81 +- 0.43 uHa/e** is own anchored sampling
(parent direct minus symmetric-bridge paired gain), metadata states no
complete verifier measurement -- **not** a standard first+second pair.
Same state/checkpoint already has new PR #538 (open, head `23b52d5`) quoting
Q-04 two accelerated first-sampler verifier runs combined
-31,894.84 +- 0.41 uHa/e, second sampler not run, disclosed; that is also
not a 2.6.2 standard pair. Lower pair-motion state (-31,959.83 +- 0.17,
one run, no PR) disclosed in #538. A same-state new PR for #141 would add
no evidence. No new PR; #141 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
second sampler still not run for this checkpoint (N=114 CPU-infeasible
here per #538 disclosure).

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; standard-pair evidence still missing, and #538 already
carries the Q-04 evidence for this checkpoint.

**Worth retrying under other conditions?** Only for a full current
research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 141 --dir runs/141-33a26b5e` on a
larger host, then NEW PR only; pair-motion lower state may be better target.

**Does it replace anything?** No. Records #141 evidence is own anchored
sampling, superseded in evidence by #538 Q-04 runs on same checkpoint.
