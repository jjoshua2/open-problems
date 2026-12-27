---
item: X-light-audit-594-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG2D/square_21_P_21_0_10
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: 33e0d93f2ad9d2d6e1b3746b66981c92a6c09264
pr: 594
---

**What I tried:** Light metadata audit of open PR #594 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 83528b6 unchanged). No sampling, no cloned code run, upstream untouched. Head 33e0d93 verified, mergeable.

**Result:** Checkpoint f5e127b2... in metadata matches #249 same pinned state; #594 is new-PR resubmission, #249 untouched. Energy -0.085416707 +/- 0.000003700 Ha/e combines reduced 16,384 first sampler -0.085413062 +/- 4.95e-06 (patched scorer main+PR10+PR8, warn/qualified) with reduced 16,384 second sampler -0.085421316 +/- 5.57e-06 (unchanged upstream v1.14.3 via 2.6 launcher, warn/qualified, physics gates pass, rhat/ess warn), agreement 1.11 sigma, 29.0 uHa/e below listed patunz -0.08538770. Honestly labeled reduced-budget first+second pair, not full standard pair; full 65,536 attempts exceeded 2h/sampler here, no scorecard. Same-state new PR adds no evidence.

**Checks skipped:** Full pair (heavy here; 2.6.2 --heg-workers 4 --chunk-size 4 research route, omit upstream).

**Worth retrying?** Full 2.6.2 research pair + upstream pair on larger host/maintainer measurement, then NEW PR only; needs cloned-code approval naming pin/operation.

**Does it replace anything?** No. Audits #594/#249 evidence class.
