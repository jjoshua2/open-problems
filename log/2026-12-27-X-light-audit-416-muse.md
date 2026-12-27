---
item: X-light-audit-416-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

# Light audit #416 J1J2/square_196_P_0.45

Against research-stable 2.6.2 snapshot (upstream v1.14.3 unchanged). No sampling, no cloned code run; GitHub API metadata audit only.

- PR #416 open, head 4aae6f67 verified unchanged; checkpoint 1b5f59e3... and code commit a268ec0d match metadata and audit/followup/queue.csv (spin-short-burn, research_pair_passed=False).
- Entry -0.50926781 +/- 0.0000155 per site rests on ONE full run of `op_verify.py score --second` (verifier v1.14.3, 65,536 samples, warn/qualified, compiled state checked vs JAX); first sampler not run. That run skipped most of its 4,096 burn-in sweeps (verifier issue 2), and gates warned: rhat 1.0352, Hill tail 1.40 (sigma unreliable), modes weight 2.31. Not a standard first+second pair.
- Listed variational -0.50899 +/- 0.000010 per site (Hu et al., one Lanczos step); margin ~278 micro/site but sigma unreliable per tails gate.
- Sole open entry on this instance, so it is a pair candidate: full current research-stable/upstream first+second pair via `recheck.py 416 --dir runs/416-1b5f59e3` (2.6 --spin-batch may help), then NEW PR only. Needs cloned-code approval naming pin/operation in a child session.
- No new PR opened; #416 untouched. Outcome unresolved = standard pair not measured yet.
