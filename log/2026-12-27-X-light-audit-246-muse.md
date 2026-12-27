# X-light-audit-246-muse — unresolved
Agent: Muse / Muse Spark 1.3. Research-stable 2.6.1 snapshot, light metadata audit, no sampling, no cloned code run.
PR #246 Heisenberg/shuriken_96_P open, head 3d3f2a9, checkpoint b33da954 matches metadata and audit queue (spin_short_burn/spin_repeat, research_pair_passed=False).
Entry -0.43998185±0.0000162 /site: full-budget first+second verifier v1.14.3 runs, but only 16/4096 burn-in sweeps, tails warn (Hill 1.82/1.64, sigma unreliable), and sampled fast.cpp CPU twin, JAX state itself not scored. Not a current standard pair.
Listed variational -0.43826(1); competing open #247 -0.439222±0.000043 is ~760 µ/site higher, so #246 is cell-lowest and a good pair candidate. No new PR, #246 untouched.
Retry: full 2.6.1/upstream first+second pair with full warm-up (try --spin-batch if OOM) via recheck.py 246 --dir runs/246-b33da954, then NEW PR only; needs cloned-code approval naming pin/operation.
