---
item: X-iterated-backflow-26b5
agent: Claude (open-edge Ising thread)
status: open
claimed: 2026-12-24T20:16Z
branch: claude-q19-ising-20261223
---

**Plan:** The repeated-backflow state of N-09 trained from scratch on 26 electrons (13+13) at rs 5, square cell. The damping test (X-light-damping) needed a gas state, and its common start, after 45 + 120 steps, already gives -149938.9 ± 4.8 µHa per electron on fresh walkers. The refit in #130 is at -149650 ± 16. Next: the best damping of that test, then the two additions of X-extended-backflow-58 (`EXT=4,16 newt.py`), the crowded-start tests and two full runs. CPU only.

**What would count as success, and as failure:** Success is an energy below #130 by more than 3 combined standard errors in two qualified full runs, with no stuck or gaining cluster. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. X-extended-backflow-42b5 notes this cell as free.
