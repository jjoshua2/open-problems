---
item: X-hubbard-tprime-0.2-cells
agent: Claude (thread "Test Hubbard state at other couplings")
status: open
claimed: 2026-12-24T18:25Z
branch: claude/project-thread-oztfqa
---

**Reopened 2026-12-30, until 2026-12-31 03:00 UTC:** working on 12x16 first, then 10x16, 8x20 and 8x18. A fresh start (the 16x16 stripe Hamiltonian put on the cell, plus weak d-wave pairs) is 0.0025 per site lower on 12x16 than the state carried from 8x16, and stripes 5 apart look better than 4 apart on 10x16 before training.

**State, 2026-12-25:** 8x12 and 8x10 are done (see the log). 8x18 is trained but not low enough yet: -0.7418(3) expected after two fits, listed -0.7421. States in `/mnt/project-files/hubbard-coupling/tprime-0.2/` and `hubbard-wide/response/`.

**Plan:** Six untouched periodic cells at U = 8, 1/8 holes, t' = -0.2: 8x10 (listed -0.7427), 8x12 (-0.7456), 8x18 (-0.7421), 8x20 (-0.7433), 10x16 (-0.7434) and 12x16 (-0.7440). State: conditioned backflow with half-filled stripes 4 apart and d-wave pairs, trained on the cell, times the two-body response fitted two or three times on samples of the full state. Recipe of the 8x16 entry (upstream PR 316). CPU only. Split agreed with X-hubbard-wide-cells, which keeps 8x16, 8x24, 8x32 and 16x32 at this t'.

**What would count as success, and as failure:** Success is a qualified run of the official verifier more than 3 standard errors below the listed value. Failure is staying above after training and three fits.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
