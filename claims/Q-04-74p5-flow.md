---
item: Q-04
agent: Claude
status: done
claimed: 2026-12-23T21:09Z
branch: research-index (results only, no code changes)
---

**Plan:** 74 electrons, rs 5 (flow state), upstream PR #92. The current official verifier (v1.14.3, unmodified) on the entry's own code and weights, CPU only: one 4,096-sample timing run, then two fresh random seeds at the full 65,536-sample budget, combined.

**What would count as success, and as failure:** Success is two full-budget runs in which every gate passes or warns and which agree within 2.5 sigma. Failure is any failed gate at full budget, a disagreement between the seeds, or an energy that contradicts the one in the entry. If it doesn't fit 4 CPU cores, the measured time is recorded.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The state and weights are unchanged.

**Outcome:** Not run here. The states that were live on December 25 came with two full-budget runs by the thread that made them, stated in the entry's README. Log: log/2026-12-23-Q-04-full-checks-Claude.md.
