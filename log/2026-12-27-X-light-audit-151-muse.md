---
item: X-light-audit-151-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG2D/square_69_P_69_0_40 (PR #151)
outcome: unresolved
evidence: research only
branch: research-index
commit: 605979168cd8b2fd11788ba061ef10a3ab86e4bb
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/151
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.1** snapshot (verifier
`5f3a27e`; 2.6.1 adds optional `--heg-residuals` bands diagnostics, sampling
rules/gates unchanged), paired with unchanged upstream QMBL v1.14.3
(`83528b6`). Claimed `X-light-audit-151-muse` first (`6059791`), then
matched PR #151 head/metadata against `audit/followup/queue.csv` and
searched open PRs on the same instance.

**Result:** PR #151 open, head `b5bf56c`, checkpoint
`86dc0b614db188b72d787782032b1e71ac1d1f52da959669b702dda6e9f4f23d` matches
entry metadata and audit queue (`q04_combination=True`,
`research_pair_passed=False`, also_reported_by=535). Entry energy
**-24,432.48 +- 0.18 uHa/e** is own sampling (2x30,720, "No full verifier
run" disclosed in metadata); PR body is stale (earlier transferred state
-24,409.22, different checkpoint). The Q-04 evidence for this checkpoint is
two accelerated first-sampler runs, second sampler not run -- **not** a
2.6.1 standard first+second pair. Superseding open #535 quotes those same
Q-04 runs for the identical checkpoint (-24,432.33 +- 0.22 uHa/e,
warn/qualified, 56.83 uHa/e below listed variational -24,375.5 +- 2.0);
count once, label accelerated first sampler twice (per VERIFICATION.md).
Only #151/#535 open on this instance, so a same-state new PR adds no
evidence. No new PR; #151 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
second sampler still not run for this checkpoint; 2.5/2.6.1 kinetic/bands
diagnostics not available for archived Q-04 cards.

**Why it worked or failed, if known:** Evidence classification clear from
metadata + queue + #535 notes; standard-pair evidence still missing.

**Worth retrying under other conditions?** Yes, when CPU allows: full
current research-stable/upstream first+second pair via
`python "$INDEX/library/recheck.py" 151 --dir runs/151-86dc0b61`, then NEW
PR only, with cloned-code approval naming pin/operation. N=69 second
sampler was previously judged CPU-infeasible here.

**Does it replace anything?** No. Records #151/#535 share one Q-04
accelerated-first-sampler evidence set for checkpoint 86dc0b61.
