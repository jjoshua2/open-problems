---
item: X-light-audit-336-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_113_P_113_0_40 (PR #336)
outcome: unresolved
evidence: research only
branch: research-index
commit: e381030f5e3ff5b71a7aac02542aa2c1a7e549c8
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/336
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`; 2.6.2 HEG workers / 2.6.1 diagnostics / 2.6 spin-batch not run in
this light lane), paired with unchanged upstream QMBL v1.14.3 (`83528b6`).
Claimed `X-light-audit-336-muse` first (`e381030`), then matched PR #336
head/metadata against `audit/followup/queue.csv` and searched open PRs on
the same instance. Avoided approved #115/#149 pair lane.

**Result:** PR #336 is open, head `51e2b811`, checkpoint
`a92ac99631763d877d1ce7bb6cbc2da5f3b13ca9987e85669139dd8649ba24da` matches
entry metadata and audit queue (category original open / capped-flow,
`research_pair_passed=False`, no Q-04 combination recorded). Entry energy
**-24,414.24 +- 0.83 uHa/e** is own sampling only (two runs of 640 samples,
1,280 total; metadata: "No full verifier run") -- **not** a research-stable
standard first+second pair and not an upstream verifier score. Listed
variational -24,355.5 +- 2.0 uHa/e, so quoted margin is 58.7 uHa/e.
No competing open entry found on HEG2D/square_113_P_113_0_40 (#336 sole
open entry), so a same-state new PR would add no evidence now. No new PR;
#336 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
neither sampler of a standard pair has been run for this checkpoint under
the current snapshot; kinetic-form tail difference disclosed in entry
(12 +- 11 uHa/e tail-summed) remains a reason to pair-verify before
relying on precision.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue; standard-pair evidence still missing for a sole entry,
and 113-electron full pair was previously CPU-infeasible on this VM under
contention.

**Worth retrying under other conditions?** Yes, on larger host / GPU /
fast-kernel route or maintainer measurement: full current
research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 336 --dir runs/336-a92ac996`, then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #336 evidence is own-sampling-only
and it remains sole open entry on HEG2D/square_113_P_113_0_40.
