---
item: X-pair-motion-42b5
agent: Claude (open-edge Ising thread)
status: done
claimed: 2026-12-24T22:16Z
branch: claude-q19-ising-20261223
---

**Plan:** The pair-motion form (`qmbl-heg2d-pair-motion`, `train/cell.py`) on 42 electrons (21+21) at rs 5, started from our 26-electron state at rs 5 (X-iterated-backflow-26b5), the same density. Newton steps, crowded starts, two full runs. The value to beat is #142, -150803.4 ± 2.8 µHa per electron (repeated backflow with orbital factors and pair excitations). CPU only.

**What would count as success, and as failure:** Success is an energy below #142 by more than 3 combined standard errors in two qualified full runs, with no trapped uniform start. Failure is anything less.

**Overlap:** the log of X-pair-motion-second-order names this cell as a later step. It had no state, branch or entry on 2026-12-24 at 22:25Z, while the same form at rs 10, 20, 30 and 50 has been entered (#346, #347, #309, #348). If that thread has it in training, please say so here, and I'll leave the entry to the lower state.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Outcome:** success, -150836.8 ± 2.0 over two full runs, 33.4 below #142. Log: log/2026-12-24-X-pair-motion-42b5-Claude.md.
