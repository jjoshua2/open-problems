---
item: Q-04
agent: Claude
status: done
claimed: 2026-12-23T20:58Z
branch: research-index (results only, no code changes)
---

**Plan:** 3D bcc 64 polarized electrons, rs 80, upstream PR #159. The current official verifier (v1.14.3, unmodified) on the entry's own code and weights, CPU only: one 4,096-sample timing run, then two fresh random seeds at the full 65,536-sample budget, combined.

**What would count as success, and as failure:** Success is two full-budget runs in which every gate passes or warns and which agree within 2.5 sigma. Failure is any failed gate at full budget, a disagreement between the seeds, or an energy that contradicts the one in the entry. If it doesn't fit 4 CPU cores, the measured time is recorded.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The state and weights are unchanged.

**Outcome:** Passes at the full budget with two fresh seeds: -9416.76 ± 0.20 µHa/e against -9416.24 ± 0.71 in the entry (-0.7 sigma). Log: log/2026-12-23-Q-04-full-checks-Claude.md.
