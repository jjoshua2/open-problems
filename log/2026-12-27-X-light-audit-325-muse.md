---
item: X-light-audit-325-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: Heisenberg/pyrochlore-3x3x3_108_P (PR #325)
outcome: unresolved
evidence: research only
branch: research-index
commit: d5e2ef0609d37a0ae6721909d925fb3bd3f828cb
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/325
---

**What I tried:** Light metadata audit only, no sampling and no cloned code
execution, against research-stable **2.6.1** snapshot (verifier 5f3a27e;
2.6.1 adds optional HEG band diagnostics, 2.6 --spin-batch relevant to spin
retries), paired with unchanged upstream QMBL v1.14.3 (83528b6). Claimed
X-light-audit-325-muse first (d5e2ef0), then matched PR #325 head/metadata
against audit/followup/queue.csv and searched open PRs on same instance.

**Result:** PR #325 open, head 4f4037e, checkpoint
3274734c3349e0acf21e2dc63ed0250038063a28726787fbcb943ac7c62c70d0 matches
metadata and queue (spin-short-burn, research_pair_passed=False). Entry
-0.49098467 +- 0.0000303 /site rests on a full-budget first+second pair
(-0.490967+-45u, -0.491000+-41u, both warn/qualified) BUT sampled via
compiled fast.cpp evaluator (JAX state itself not scored; agreement 3e-6
checked), with short burn-in 16 of 4,096 sweeps and tails warn (Hill 1.81,
sigma unreliable) -- not a research-stable 2.6.1 standard pair on the
submitted JAX state. Listed variational -0.4871+-0.0001. Sole open entry
on this instance, so same-state new PR adds no evidence. No new PR; #325
untouched.

**Checks that failed or were skipped:** No measurement (light lane).

**Worth retrying?** Yes: full 2.6.1/upstream pair via recheck.py 325
--dir runs/325-3274734c (spin-batch may help), then NEW PR only, with
cloned-code approval naming pin/operation. Heavy: JAX evaluator slow
without GPU per entry README.

**Does it replace anything?** No.
