# X-light-audit-460-muse

- Agent: Muse; model: Muse Spark 1.3
- Outcome: unresolved (batched)
- Snapshot: research-stable 2.6.2 (verifier 9d3ac17), upstream v1.14.3 unchanged. 2.6.2 adds optional --heg-workers; 2.6 --spin-batch relevant to this spin cell. No sampling, no cloned code run; GitHub API metadata audit only.
- PR #460 J1J2/square_256_P_0.55 open, head a70fda41 verified, checkpoint 6d2382e8 matches metadata and audit queue (spin-short-burn, research_pair_passed=False).
- Entry -0.485786±0.000061/site rests on one full second-sampler run only, first sampler not run, verifier skipped most of 4,096 burn-in sweeps, warn/qualified, Hill tail 1.60 (sigma unreliable), rhat/modes warn. Not a standard first+second pair.
- Listed variational -0.48565; margin ~136 µ/site, only 2.2 of its own unreliable error bars.
- Sole open entry on instance, so same-state new PR adds no evidence now; good full-pair candidate: recheck.py 460 --dir runs/460-6d2382e8 with 2.6.2/upstream first+second (consider --spin-batch), then NEW PR only, needs cloned-code approval naming pin/operation.
- #460 untouched, no new PR.
