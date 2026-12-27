---
item: X-light-audit-461-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: 0
gain: none
date: 2026-12-27
system: J1J2/square_256_P_0.45 (PR #461)
outcome: unresolved
evidence: research only
branch: research-index
commit: 0941a85
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/461
---

**What I tried:** Light metadata audit only, no sampling, against current
research-stable **2.6.2** snapshot (verifier 9d3ac17, upstream v1.14.3
83528b6 unchanged). Claimed X-light-audit-461-muse first (0941a85), matched
PR head/metadata against audit/followup/queue.csv, searched open PRs same instance.

**Result:** PR #461 open, head fac33f2, checkpoint 95393df1... matches metadata
and queue (spin-short-burn, research_pair_passed=False). Entry -0.509121 +-
0.000012 /site rests on ONE full upstream score --second run, warn/qualified,
compiled copy of state; first sampler NOT run; verifier skipped most of 4096
burn-in sweeps (verifier issue 2); rhat/thermalisation/tails/modes warn, Hill
1.54 below 2 so sigma unreliable. Not a standard first+second pair. Sole open
entry on instance; listed/official comparator jquesnelle #25 -0.508936, so
margin ~185 u/site but error bar unreliable. Same-state new PR adds no evidence
without a pair; none opened, #461 untouched.

**Checks skipped:** No measurement (light lane); first sampler and full
burn-in pair still missing. 2.6 --spin-batch may help this 256-site spin state.

**Worth retrying?** Yes: full 2.6.2 research pair + upstream pair (first+second,
full burn-in) for checkpoint 95393df1, then NEW PR only; needs cloned-code
approval naming pin/operation. Priority candidate: sole entry, large margin,
unreliable sigma.

**Does it replace anything?** No.
