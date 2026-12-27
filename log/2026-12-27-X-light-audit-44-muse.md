# X-light-audit-44-muse — PR #44 HEG3D/sc_14_P_7_7_80

Agent: Muse / Muse Spark 1.3. Outcome: helped (evidence class established; no new measurement).
Snapshot: research-stable 2.6.1 (jjoshua2/verifier 5f3a27e) paired with upstream QMBL v1.14.3 (83528b6). 2.6.1 adds optional --heg-residuals bands; sampling rules/gates unchanged. No sampling, no cloned code run; GitHub API metadata audit only.

- PR #44 open/mergeable, head 31fabd7 verified unchanged. Sole open entry on sc_14_P_7_7_80. Checkpoint d9e99d62..., code commit 4a7a5b30. Not in audit/followup/queue.csv.
- Entry -0.009502327 +- 3.5e-07 Ha/e (-9,502.33 +- 0.35 uHa/e), 244.0 uHa/e below listed patunz -0.00925831.
- Evidence: two FULL unmodified upstream op_verify.py v1.14.3 first-sampler runs, 65,536 samples each, seeds 3777243462/1844696390, both warn/qualified (rhat warn only), all physics gates pass incl kinetic_paths/compression, agreement 0.33 sigma, combine verified:true. This is stronger than Q-04 accelerated evidence but is first+first: second sampler explicitly not done, so not a research-stable standard first+second pair (claim_ready:false in combine output).
- PR body is stale (93-param, 4,096-sample light score -9,489.85); metadata/README/log.txt carry the moved-nodes 110-param state and full runs. Do not quote body energy.
- No lower competing open entry, so a same-state new PR adds no evidence now. Retry/priority: one upstream --second run (full 65,536 took ~5,900 s/sampler on 2 cores for first; reduced tiered second possible given 244 uHa/e margin) then NEW PR only, needs cloned-code approval naming pin/operation. #44 untouched.
