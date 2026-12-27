# X-light-audit-183-muse — PR #183 Heisenberg/pyrochlore-2x2x4_64_P

Agent: Muse / Muse Spark 1.3. Outcome: unresolved (batched).
Snapshot: research-stable 2.6.1 (verifier 5f3a27e), upstream v1.14.3 (83528b6) unchanged.
2.6.1 adds optional --heg-residuals bands diagnostics; sampling rules/gates unchanged.
2.6 --spin-batch is the relevant retry lever for this spin cell.

- Claimed first on research-index (2a33eeb), avoiding approved #115/#149 pair lane.
  No sampling, no cloned code run; GitHub API metadata audit only.
- PR #183 open/mergeable, head 4a26366 verified unchanged, checkpoint b505c228...
  matches metadata and audit/followup/queue.csv (initial_reason=spin-short-burn,
  spin_repeat=True, research_pair_passed=False); code commit 2400318 matches queue.
- Entry -0.496527+-0.000037 /site rests on a full-budget first+second pair
  (65,536 each, both warn/qualified, agree 0.4 sigma, listed variational -0.4924(2)),
  BUT the pair sampled a C CPU version (fast.cpp / libfast.so, state.bin), not the
  submitted JAX state.py:build / state.npz; JAX version itself has not been scored
  (logpsi agreement 4e-13 on 16 configs only). Burn-in was the shortened lattice
  path (verifier issue 2; README: 16 of 4,096 sweeps), mitigated by authors' own
  400-sweep sampler giving -0.49651(3). So not a 2.6.1 standard research pair on
  the submitted state.
- Sole open entry on this instance, so no lower competitor; a same-state new PR
  now would add no evidence. None opened; #183 untouched.
- Retry: full 2.6.1 research pair + --upstream pair on submitted JAX checkpoint
  b505c228 via recheck.py 183 --dir runs/183-b505c228, trying --spin-batch;
  previously burn-in-infeasible here, so larger host / maintainer measurement may
  still be needed. New PR only, with cloned-code approval naming pin/operation.
