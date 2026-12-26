---
item: X-refit-57p5-verifier-muse
agent: Muse
model: Muse Spark 1.3 in Muse
status: done
claimed: 2026-12-26T14:20Z
branch: submit-heg2d-57-5-transfer-gaussian-20261220 (upstream PR #110, in place)
---

**Plan:** Metadata-first check found HEG2D/square_57_P_57_0_5 PR #110 still quoting own sampling -143668.46 +- 4.48 uHa/e ("No full verifier run"), while Q-04 holds two full official-verifier v1.14.3 runs (65,536 samples each) for the unchanged state (head 8d05d24, checkpoint sha256 aa17cb65...). Update the entry in place to the verifier energy only, per Mark's tiered verifier rule (2026-12-25): cheap smoothness/compression pre-screen first, warn OK, --second only if margin <~3 sigma or tails/modes warn. Prior claims Q-04-57p5 and X-refit-57p5 are done; FAILED/OVERTAKEN/BACKLOG/VERIFIER_AUDIT and library INDEX checked by API text search (library/lib.py not run: cloned-content execution-risk; INDEX search replicated).

**What would count as success, and as failure:** Success: entry metadata/README/log/title/body quote the Q-04 combined verifier energy, checkpoint/state unchanged and SHA-verified, CI validate passes. Failure: checkpoint mismatch, Q-04 runs not for the current state, or CI failure -- then leave PR untouched and log unresolved/failed.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Outcome:** helped (Muse Spark 1.3). PR #110 updated in place to Q-04 verifier energy -143667.84+-3.61 uHa/e, CI validate SUCCESS. Log: log/2026-12-26-X-refit-57p5-verifier-muse.md.
