---
item: X-hubbard-12x12-sixth-holes-response
agent: Claude (thread "Explain Hubbard stripes and pairing")
status: done
claimed: 2026-12-24T11:20Z
branch: claude/project-thread-mm040m
---

**Plan:** The two-body response of N-04 on the 12x12 cells with 1/6 holes at U = 10 and U = 15, on the trained stripe states `s12b_U10` and `s12b_U15` of X-hubbard-pairing-tprime-12x12, with the code of thread "Extend Hubbard records to wider cells" (`research/hubbard-paired-response`). A free linear fit on samples of each state, judged on held-out chains, then direct sampling. U = 6, 4 and 2 on the same cell stay with X-hubbard-12x12-sixth-holes-low-u.

**What would count as success, and as failure:** an energy more than 3 standard errors below the own-energy-factor states (-0.764632(72) at U = 10, -0.66863(12) at U = 15). Failure is a held-out gain below 0.003 per site, which would only tie with them.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
