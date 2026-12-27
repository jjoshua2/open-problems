---
item: X-pair24-46-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: open
claimed: 2026-12-27T01:05Z
branch: none yet (new PR only if pair passes)
---

**Plan:** Research-stable 2.4 / upstream pair (first+second) for PR #46 HEG2D/square_21_P_21_0_20 checkpoint 0b68552a, whose entry energy rests on Q-04 accelerated first-sampler runs (audit queue: research_pair_passed=False). Avoiding #15/#17/#22/#249 pending approval and #38 claimed by another lane. New PR only, #46 untouched; lower iterated-backflow #345 open on the cell, disclosed.

**What would count as success, and as failure:** Success = both samplers qualified, combined below listed patunz -0.04645639 Ha/e, gates pass/warn disclosed, then NEW PR superseding #46. Failure/unresolved = blocked, timeout, or above listed; no own-sampler or accelerated energy quoted as a standard pair.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** Q-04 accelerated evidence is not a standard pair per 2.2/2.4 audit; this is the first+second pair on the capped/refitted state only.
