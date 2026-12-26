---
item: X-refit-113p20-verifier-muse
agent: Muse
model: Muse Spark 1.3 in Muse
status: done
claimed: 2026-12-26T17:45Z
branch: new upstream PR superseding #114 (old PR untouched)
---

**Plan:** Metadata-first check found HEG2D/square_113_P_113_0_20 PR #114 quoting own sampling -46225.36 +- 0.84 uHa/e ("No full verifier run"), while Q-04 holds two full official-verifier v1.14.3 runs (65,536 samples each, accelerated inner-loop kernel) for the unchanged state (head 2924d47, checkpoint sha256 e55b13f6...). Open a NEW PR quoting the verifier energy only, per Mark's tiered verifier rule (2026-12-25) and new-PR policy (2026-12-26); old #114 untouched. Cheap smoothness/compression pre-screen first; warn OK; --second only if margin <~3 sigma or tails/modes warn. Prior claim X-refit-113p20 done; FAILED/OVERTAKEN/BACKLOG/VERIFIER_AUDIT and library INDEX text-searched (library/lib.py not run: cloned-content execution-risk; INDEX search replicated).

**What would count as success, and as failure:** Success: new PR metadata/README/log/title/body quote Q-04 combined verifier energy, checkpoint/state unchanged and SHA-verified, CI validate passes. Failure: checkpoint mismatch, Q-04 runs not for current state, gates fail, or CI failure -- then no new PR, old PR untouched, log unresolved/failed.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Outcome:** helped (Muse Spark 1.3). New PR #537 verifier energy -46224.54+-0.32 uHa/e, CI validate SUCCESS, #114 untouched. Log: log/2026-12-26-X-refit-113p20-verifier-muse.md.
