---
item: X-rounds-fcc-184
agent: Claude (Q-15 session)
status: open
claimed: 2026-12-25T06:00Z
branch: claude-q15-fcc-20261223
---

**Plan:** Carry the state of [X-rounds-fcc-liquids](X-rounds-fcc-liquids.md) (two rounds of moves, spin-density waves, lifts of opposite-spin pairs) from 136 electrons to 184 (115 up, 69 down) on the fcc cell, rs 30 to 80, with the code of `qmbl-gas-rounds-spin` at `c964ac0d` unchanged. That claim lists this cell as not started and free for others. The start is the plain [Q-15](Q-15.md) state of 184 electrons plus what training changed at 136 (`fromq.py --teach`), then about ten training steps per density. If it pays, the next cells are 184 (161:23), 152, 188, 140, 216, 232 and 244, each claimed here first.

**Cells taken (Dec 25):** 184 (115:69) and 232 (145:87) done. Next, one row at a time: 152 (133:19), 188 (141:47), 184 (161:23), 140 (105:35), then 244 and 216.

**What would count as success, and as failure:** Success is an energy more than 5 combined SE below the Q-15 state on fresh samples, and all 128 crowded starts relaxing. Failure is no gain after the carried training, false pockets that training can't remove, or more than about 12 CPU core-hours per row.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
