---
item: Q-04
agent: Claude
status: done
claimed: 2026-12-23T22:01Z
branch: claude/project-thread-hsu13k
---

**Plan:** The verifier's second sampler (`score --second`, one-electron moves and the other local-energy code) on the 3D 14-electron cells at rs 40, 60 and 90 (upstream PRs #51, #50, #65), at 65,536 samples. Each is combined with the first of the two seeds already run.

**What would count as success, and as failure:** Success is `claim_ready: true` for the pair: the second run qualifies and agrees within 2.5 sigma. Failure is a failed gate or a disagreement. Either is recorded.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Result:** all three pass and are claim-ready. Scorecards and logs: https://github.com/jjoshua2/open-problems/pull/28
