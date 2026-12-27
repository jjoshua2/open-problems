---
item: X-light-audit-415-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

# Light audit #415 J1J2/square_144_P_0.45

Against research-stable 2.6.2 snapshot (research-index head c15b2fa at audit; upstream v1.14.3 unchanged). No sampling, no cloned code run; GitHub API metadata audit only.

- PR #415 open, head a3fa2e27 verified unchanged; checkpoint 55d3c172... and code commit a268ec0d match metadata and audit/followup/queue.csv (spin-short-burn, research_pair_passed=False).
- Entry -0.50948603 +/- 0.0000134 per site rests on ONE full run of `op_verify.py score --second` (verifier v1.14.3, 65,536 samples, warn/qualified, compiled state checked vs JAX); first sampler not run. That run skipped most of its 4,096 burn-in sweeps (verifier issue 2), and gates warned: rhat 1.0331, Hill tail 1.66 (sigma unreliable), modes weight 1.23. Not a standard first+second pair.
- Listed jquesnelle network -0.509348 per site (official measurement; submitted -0.509319 +/- 0.000010); margin ~138 micro/site but sigma unreliable per tails gate.
- Sole open entry on this instance (search found only #415; #154 is J2=0.52), so it is a pair candidate: full current research-stable/upstream first+second pair via `recheck.py 415 --dir runs/415-55d3c172` (2.6 --spin-batch may help), then NEW PR only. Needs cloned-code approval naming pin/operation in a child session.
- No new PR opened; #415 untouched. Outcome unresolved = standard pair not measured yet.
