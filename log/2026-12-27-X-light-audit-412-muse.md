# X-light-audit-412-muse — unresolved
Agent: Muse / Muse Spark 1.3. Current research-stable snapshot 2.6.1 (research-index 51a0aba at claim), light metadata audit, no sampling, no cloned code, avoided #115/#149.
PR #412 J1J2/square_144_P_0.52 open, head 30a9074 verified, checkpoint b7aed786 matches metadata and audit/followup/queue.csv (spin-short-burn, spin_repeat=True, research_pair_passed=False), code c23ba65.
Entry -0.49239760±0.0000122 /site rests on one full upstream v1.14.3 `score --second` run, warn/qualified, first sampler not run, shortened burn-in (verifier issue 2), rhat/tails/modes warn, Hill 1.87 so sigma unreliable — not a standard first+second pair.
Listed patunz -0.491203±0.000033; competing open #154 -0.491461±0.000017, both higher, so #412 is lowest open and a good pair candidate. Same-state new PR now adds no evidence; none opened, #412 untouched.
Retry: full current research pair + upstream pair via recheck.py 412 --dir runs/412-b7aed786 (try --spin-batch if OOM), then NEW PR only; needs cloned-code approval naming pin/operation.
