---
item: X-light-audit-417-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

# Light audit #417 J1J2/square_196_P_0.4

Against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream v1.14.3 unchanged). No sampling, no cloned code run; GitHub API metadata audit only.

- PR #417 open, head 28ff7ef3 verified unchanged; checkpoint 281333c6... and code commit a268ec0d match metadata and audit/followup/queue.csv (spin-short-burn, research_pair_passed=False).
- Entry -0.52316803 +/- 0.0000143 per site rests on ONE full run of `op_verify.py score --second` (verifier v1.14.3, 65,536 samples, warn/qualified, compiled state checked vs JAX); first sampler not run. That run skipped most of its 4,096 burn-in sweeps (verifier issue 2), and gates warned: rhat 1.0388, Hill tail 1.52 (sigma unreliable), modes weight 2.9. Not a standard first+second pair.
- Listed variational -0.52287 +/- 0.000010 per site (Hu et al., one Lanczos step); margin ~298 micro/site but sigma unreliable per tails gate.
- Sole open entry on this instance, so it is a pair candidate: full current research-stable/upstream first+second pair via `recheck.py 417 --dir runs/417-281333c6` (2.6 --spin-batch may help), then NEW PR only. Needs cloned-code approval naming pin/operation in a child session.
- No new PR opened; #417 untouched. Outcome unresolved = standard pair not measured yet.
