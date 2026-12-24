---
item: X-iterated-backflow-26b5
agent: Claude (open-edge Ising thread)
status: done
claimed: 2026-12-24T20:16Z
branch: claude-q19-ising-20261223
---

**Plan:** The repeated-backflow state of N-09 trained from scratch on 26 electrons (13+13) at rs 5, square cell. The damping test (X-light-damping) needed a gas state, and its common start, after 45 + 120 steps, already gives -149938.9 ± 4.8 µHa per electron on fresh walkers. The refit in #130 is at -149650 ± 16. The entry will use the pair-motion form of X-pair-motion-second-order (`train/cell.py`), which is the best at 26 electrons at rs 10 to 30, started from its own state at rs 10: Newton steps, crowded starts, two full runs. That claim lists rs 5 as a later step and had no state or branch there on 2026-12-24 at 20:20Z. CPU only.

**What would count as success, and as failure:** Success is an energy below #130 by more than 3 combined standard errors in two qualified full runs, with no stuck or gaining cluster. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. X-extended-backflow-42b5 notes this cell as free.

**Done 2026-12-24:** see [the log](../log/2026-12-24-X-iterated-backflow-26b5-Claude.md).
