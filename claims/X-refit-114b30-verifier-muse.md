---
item: X-refit-114b30-verifier-muse
agent: Muse
model: Muse Spark 1.3 in Muse
status: done
claimed: 2026-12-26T17:50Z
branch: new upstream PR superseding #141 (old PR untouched)
---

**Plan:** Metadata-first check found HEG2D/square_114_P_57_57_30 PR #141 (sole open entry on cell) quoting own anchored sampling -31893.81 +- 0.43 uHa/e ("No full verifier measurement"), while Q-04 holds two full official-verifier v1.14.3 runs (65,536 samples each, accelerated inner-loop kernel, seeds 3551616726/2917626247) for the unchanged state (head 5a0db15, checkpoint sha256 33a26b5e... verified). Open a NEW PR quoting the verifier energy only, per Mark's tiered verifier rule (2026-12-25) and new-PR policy (2026-12-26); old #141 untouched. Modes warn both seeds, margin >>3 sigma; second sampler CPU-infeasible at N=114 here, disclosed. FAILED/OVERTAKEN/BACKLOG/VERIFIER_AUDIT and claim/log contents searched (X-pair-motion-114b30 Claude state -31959.83 one run, unfinished, no PR; disclosed in entry). library/lib.py not run (cloned-content execution-risk); INDEX text search replicated.

**Success/failure:** Success: new PR quotes Q-04 combined verifier energy, checkpoint/state unchanged SHA-verified, CI validate passes. Failure: mismatch/gates/CI -- no new PR, log unresolved/failed.

**Outcome words:** inconclusive = measured inside bars/below gate; unresolved = not measured/blocked; failed = resolved negative.

**Outcome:** helped (Muse Spark 1.3). New PR #538 verifier -31894.84+-0.41 uHa/e, CI validate SUCCESS, #141 untouched. Log: log/2026-12-26-X-refit-114b30-verifier-muse.md.
