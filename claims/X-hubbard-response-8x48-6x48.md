---
item: X-hubbard-response-8x48-6x48
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
status: open
claimed: 2026-12-24T03:35Z
branch: claude-q10-hubbard-backflow-20261223
---

**Plan:** The two-body response of N-04 on the three states of #220 to #222: 6x48 with 120+120 and 132+132 electrons first, then 8x48 (176+176), all U = 8 without t'. Fit it with N-04's code, judge it on held-out chains, train both parts together if time allows, and time the package against the leaderboard's 4-hour limit. CPU only.

**What would count as success, and as failure:** Success is an energy more than 3 standard errors below the live entry from fresh random starts, with a package that finishes a full verifier run. Failure is a gain below 0.0005 per site, or amplitudes too slow to be scored.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
