---
item: X-light-audit-114-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_113_P_113_0_20 (PR #114)
outcome: unresolved
evidence: research only
branch: research-index
commit: 5573cbf49427edeef1888ca99f1294fd7fb9a28f
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/114
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot (verifier
`9d3ac17`; 2.6.2 adds optional `--heg-workers` CPU parallelism for research
score/pair, sampling rules/gates unchanged), paired with unchanged upstream
QMBL v1.14.3 (`83528b6`). Claimed `X-light-audit-114-muse` first
(`5573cbf`), then matched PR #114 head/metadata against
`audit/followup/queue.csv` and searched open PRs on the same instance.

**Result:** PR #114 open, head `2924d47`, checkpoint
`e55b13f6175125043b7c8ce7a579da2d50107693c3f87bb7d50142dbe5e1044c` matches
entry metadata and audit queue (`q04_combination=True`,
`research_pair_passed=False`, also_reported_by=537). Entry energy
**-46,225.36 +- 0.84 uHa/e** is own sampling (2x7,680, "No full verifier
run" disclosed in metadata). The Q-04 evidence for this checkpoint is two
accelerated first-sampler runs, second sampler not run -- **not** a 2.6.2
standard first+second pair. Superseding open #537 quotes those same Q-04
runs for the identical checkpoint (-46,224.54 +- 0.32 uHa/e,
warn/qualified, 194.54 uHa/e below listed variational -46,030 +- 5);
count once, label accelerated first sampler twice (per VERIFICATION.md).
Only #114/#537 open on this instance, so a same-state new PR adds no
evidence. No new PR; #114 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
second sampler still not run for this checkpoint; 2.5+ kinetic/residuals
diagnostics and 2.6.2 worker settings not available for archived Q-04 cards.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue + #537 notes; standard-pair evidence still missing.

**Worth retrying under other conditions?** Yes, when CPU allows: full
current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 114 --dir runs/114-e55b13f6` (2.6.2
`--heg-workers 4 --chunk-size 4` may help the research pair on expensive
HEG states), then NEW PR only, with cloned-code approval naming
pin/operation. N=113 second sampler was previously judged CPU-infeasible
here.

**Does it replace anything?** No. Records #114/#537 share one Q-04
accelerated-first-sampler evidence set for checkpoint e55b13f6.
