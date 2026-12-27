---
item: X-light-audit-414-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

# Light audit #414 J1J2/square_144_P_0.55

Against research-stable 2.6.2 snapshot (research-index head 896a45c at audit; upstream v1.14.3 unchanged). No sampling, no cloned code run; GitHub API metadata audit only.

- PR #414 open, head 5531fd98 verified unchanged; checkpoint f68c2f7b... and code commit c23ba651 match metadata and audit/followup/queue.csv (spin-short-burn, research_pair_passed=False).
- Entry -0.48629389 +/- 0.0000342 per site rests on ONE full run of `op_verify.py score --second` (verifier v1.14.3, 65,536 samples, warn/qualified, compiled state checked vs JAX); first sampler not run. That run skipped most of its 4,096 burn-in sweeps (verifier issue 2), and gates warned: rhat 1.0209, Hill tail 1.53 (sigma unreliable), modes weight 0.669. Not a standard first+second pair.
- Listed variational -0.486068 +/- 0.000010 per site; margin ~226 micro/site but sigma unreliable per tails gate.
- Sole open entry on this instance (search found only #414), so it is a pair candidate: full current research-stable/upstream first+second pair via `recheck.py 414 --dir runs/414-f68c2f7b` (2.6 --spin-batch may help), then NEW PR only. Needs cloned-code approval naming pin/operation in a child session.
- No new PR opened; #414 untouched. Outcome unresolved = standard pair not measured yet.
