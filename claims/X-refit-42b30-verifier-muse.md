---
item: X-refit-42b30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-26T13:45Z
branch: submit-heg2d-42-P-21-21-30-three-body-20261217 (PR #43, in place)
---

**Plan:** Metadata-first check: HEG2D/square_42_P_21_21_30 PR #43 still quotes own-sampling -31923.5 +- 5.0 uHa/e (2048 samples, "local verifier light score not run"), while Q-04 held two full official-verifier v1.14.3 runs (65536 each, combined -31922.34 +- 0.72, passes, crowded clear) for the unchanged state. Grepped all claim contents: Q-04-42b30 done, no active overlap. Ran `library/lib.py find backflow cusp`. Update PR #43 metadata/README/log/body to the verifier energy in place, state/checkpoint unchanged. Tiered rule: margin >>3 sigma vs listed, no --second needed (modes/rhat/tails warn disclosed).

**What would count as success, and as failure:** Success: PR #43 updated to Q-04 verifier energy, CI validate SUCCESS, mergeable. Failure: checkpoint SHA mismatch, audit flag, or CI failure - then leave PR untouched and log unresolved/failed.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Lower pair-motion PR #309 open for same cell; #43 left open, not closed.

**Outcome:** helped. PR #43 updated to Q-04 verifier -31922.34 +- 0.72 uHa/e, CI validate SUCCESS, head de28cbfd. Log: log/2026-12-26-X-refit-42b30-verifier-muse.md.
