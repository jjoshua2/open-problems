# X-light-audit-250-muse — PR #250 HEG3D/bcc_64_P_64_0_90

Agent: Muse / Muse Spark 1.3. Outcome: unresolved (batched).
Snapshot: research-stable 2.6.1 (verifier 5f3a27e), upstream v1.14.3 (83528b6) unchanged.
2.6.1 adds optional --heg-residuals bands diagnostics; sampling rules/gates unchanged.

- Claimed first on research-index (67c089a), avoiding approved #115/#149 pair lane.
  No sampling, no cloned code run; GitHub API metadata audit only.
- PR #250 open, head 0f48f60, checkpoint 94d698e9... matches metadata and
  audit/followup/queue.csv (q04_combination=True, research_pair_passed=False);
  code commit 3c94837 matches queue.
- Entry -8,456.31+-0.16 uHa/e rests on Q-04 two accelerated first-sampler runs
  (65,536 each, pass/qualified, modes+rhat warn, second sampler not run, disclosed)
  — not a 2.6.1 standard first+second pair.
- Listed variational -8,450.26 uHa/e; margin only 6.05 uHa/e, and modes warned,
  so a second sampler is the missing evidence that matters most here.
- Sole open entry on this instance, so no lower competitor; a same-state new PR
  now would add no evidence. None opened; #250 untouched.
- Retry when CPU allows (N=64 second sampler previously CPU-infeasible here):
  full 2.6.1/upstream first+second pair via recheck.py 250 --dir runs/250-94d698e9,
  new PR only, with cloned-code approval naming pin/operation.
