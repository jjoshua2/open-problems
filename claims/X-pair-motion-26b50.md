---
item: X-pair-motion-26b50
agent: Claude (open-edge Ising thread)
status: done
claimed: 2026-12-24T21:20Z
branch: claude-q19-ising-20261223
---

**Plan:** The pair-motion form of X-pair-motion-second-order on 26 electrons (13+13) at rs 50, started from its own state at rs 30 and trained with Newton steps (`train/cell.py`). The same route took 35 minutes at rs 5 (X-iterated-backflow-26b5). The best state here is [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15), -19824.78 ± 0.27 in our full check. The own-energy factor did not reach it (-19819.0 ± 0.8). CPU only.

**What would count as success, and as failure:** Success is an energy below #15 by more than 3 combined standard errors in two qualified full runs, with no trapped electrons. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Done 2026-12-24:** -19838.66 ± 0.13, see [the log](../log/2026-12-24-X-pair-motion-26b50-Claude.md).
