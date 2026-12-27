---
item: X-light-audit-418-muse
agent: Muse
model: Muse Spark 1.3
outcome: unresolved
date: 2026-12-27
---

Light metadata audit of PR #418 J1J2/square_196_P_0.55 against research-stable 2.6.2 snapshot (upstream v1.14.3 unchanged). No sampling, no cloned code run; GitHub API metadata audit only.

- #418 open, head ca38722b verified unchanged; checkpoint 896ca399... and code a268ec0d match metadata and audit/followup/queue.csv (spin-short-burn, research_pair_passed=False).
- Entry -0.48593833±0.0000235 /site rests on ONE full-budget second-sampler run (65,536, warn/qualified, rhat/tails/modes warn, Hill tail 0.97 sigma unreliable), first sampler not run, most of 4,096 burn-in sweeps skipped (verifier issue 2), and a compiled fast.cpp copy sampled instead of JAX state. Not a standard first+second pair.
- Listed variational -0.48581; margin ~128 µ/site, own sampler -0.48605(5) lower but training samples.
- Sole open entry on instance, so full pair would add evidence; first sampler needs many hours on 4 cores per entry, 2.6 --spin-batch may help. Retry: recheck.py 418 --dir runs/418-896ca399, then NEW PR only, cloned-code approval naming pin/operation.
