---
item: X-light-audit-99-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: HEG3D/sc_66_P_33_33_5 (PR #99)
outcome: unresolved
evidence: research only
branch: research-index
commit: ab8b939e49a3f18d01af69473298525316cc7186
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/99
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against current research-stable **2.6.2** snapshot
(jjoshua2/verifier `9d3ac170`; 2.6.2 adds optional `--heg-workers 4
--chunk-size 4` CPU research runs, scoring/samplers unchanged), paired with
unchanged upstream QMBL v1.14.3. Claimed `X-light-audit-99-muse` first
(`ab8b939`), then matched PR #99 head/metadata against
`audit/followup/queue.csv` and searched open PRs on the same instance.

**Result:** PR #99 is open, head `4c2c820b`. Current entry (2026-12-25
pair-amplitude, Claude Code) checkpoint
`e15943b22577b10daf02d43dd985e0ec2e46e553c4167d40f6dd18ccd9ffd7c3`, code
`75b2d9b4`, energy **-77,277.5 +- 3.7 uHa/e**, 131,072 samples. Evidence is
**not** a standard first+second pair and **not** an official verifier run:
two 65,536-sample runs (all-electron moves -77,280.1+-4.9; one-electron
moves -77,274.1+-5.5, agree 0.8 sigma) through verifier `evaluate()`
v1.14.3 with authors' own CPU inner-loop kernels; run 2 warm-up 300 sweeps
vs verifier 2000, kinetic check 64 vs 256 samples, tails warn on run 2;
local-energy match 3e-9 Ha/e on test configurations disclosed.

Audit queue row for #99 is `q04-previous`, `superseded=True`, checkpoint
`7f77725c...` -- the earlier SJB state (-77,187.5 uHa/e), not the current
`e15943b2` state. Queue Q-04 evidence does not cover the current
checkpoint; `recheck.py 99 --q04` would replay the old state only.

Listed variational -75,830+-20 uHa/e; entry 1,447 uHa/e below. No lower
competing open entry found for HEG3D/sc_66_P_33_33_5 (#99 sole open entry),
so the current state is a good standard-pair candidate, but a 66-electron
rs5 unmodified pair is heavy on this VM. No new PR; #99 untouched.

**Checks that failed or were skipped:** No measurement (light lane);
standard first+second pair still not run for checkpoint `e15943b2`.

**Why it worked or failed, if known:** Evidence classification clear from
metadata/README + queue; standard-pair evidence missing for a sole entry,
and the queue row refers to a replaced state.

**Worth retrying under other conditions?** Yes: full current
research-stable pair + `--upstream pair` first+second for checkpoint
`e15943b2` (consider 2.6.2 `--heg-workers 4 --chunk-size 4` for the
research run, same settings both samplers; omit for upstream), then NEW
PR only, with cloned-code approval naming pin/operation.

**Does it replace anything?** No. Records #99 current-state evidence is
own-kernel evaluate() only, queue Q-04 row is for the replaced state, and
#99 remains sole open entry on HEG3D/sc_66_P_33_33_5.
