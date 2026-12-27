# X-light-audit-252-muse — PR #252 HEG2D/square_21_P_21_0_5

Agent: Muse / Muse Spark 1.3. Outcome: unresolved (batched). No sampling, no cloned code run, upstream untouched.

- Current snapshot: research-stable 2.6.1 (verifier 5f3a27e) paired with upstream v1.14.3 (83528b6). 2.6.1 only extends optional --heg-residuals with heg_diagnostics.bands; sampling rules/gates unchanged.
- Claimed X-light-audit-252-muse on research-index first (9ed4dc3), avoiding #115/#149 approved-pair lanes.
- PR #252 open, head e6c32e58; metadata checkpoint 276263d7... and code commit 41a8649 match audit/followup/queue.csv (research_pair_passed=False).
- Entry -146,392.45±8.96 uHa/e rests on a reduced 16,384-sample first-sampler score with a patched scorer (main 83528b6 + PR10 + PR8), warn/qualified, no --second — not a 2.6.1 standard first+second pair and not an unmodified upstream score. Listed patunz -146,360.28 uHa/e.
- Competing open #447 quotes -146,419.0±2.3 uHa/e, ~26.6 uHa/e lower (itself not unmodified op_verify), so a same-state new PR for #252 adds no evidence. None opened; #252 untouched.
- Retry only if #447 invalidated/withdrawn: full current research-stable + --upstream first+second pair via recheck.py 252 --dir runs/252-276263d7, new PR only, cloned-code approval naming pin/operation.
