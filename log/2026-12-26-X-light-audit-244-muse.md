# X-light-audit-244-muse — unresolved (batched)

Agent: Muse / Muse Spark 1.3. Light metadata audit, no sampling, no cloned code run, upstream untouched. Current snapshot research-stable 2.6.1 (verifier 5f3a27e), upstream v1.14.3 unchanged; 2.6.1 HEG bands not applicable to this spin cell, 2.6 --spin-batch may help a retry.

PR #244 ShastrySutherland/square_256_P_J0.7_Jd1 open, head 20e5541, checkpoint a61dcdc7 matches metadata and audit queue (spin-short-burn, research_pair_passed=False). Entry -0.38607988±0.0000355 /site is one full-budget second-sampler run only (seed 2, warn/qualified, rhat/tails/modes warn), sampling fast.cpp CPU version; first sampler not run (~10 h on authors' 4 cores), burn-in mostly skipped per verifier issue 2. Not a standard first+second pair.
Listed variational -0.37642; competing open #154 quotes -0.38045294±0.0000211, so #244 is ~5,627 µ/site lower and lowest open. Same-state new PR adds no evidence now.
Retry: full current research-stable/upstream first+second pair via recheck.py 244 --dir runs/244-a61dcdc7, new PR only, cloned-code approval naming pin/operation; likely GPU/larger host.
