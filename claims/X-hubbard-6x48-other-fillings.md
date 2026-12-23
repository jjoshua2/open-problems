---
item: X-hubbard-6x48-other-fillings
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
status: open
claimed: 2026-12-23T20:15Z
branch: claude-q10-hubbard-backflow-20261223
---

**Plan:** The two listed 6x48 cells at U = 8 without t' that no claim covers: 132+132 electrons (1/12 holes, the filling of 8x48) and 120+120 (1/6 holes). Carry the state trained on 8x48 (Q-10) to 132+132 and train it there briefly; for 120+120 find the stripe period first. Then the full verifier run with two seeds each. CPU only. Does not touch 126+126 (#179) or U = 12.

**What would count as success, and as failure:** Success is a verifier energy more than 3 standard errors below the best open entry: -0.6730 (#30) at 132+132, and below the listed -0.82075 at 120+120. Failure is staying above.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
