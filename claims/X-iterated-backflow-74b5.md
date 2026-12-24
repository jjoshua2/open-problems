---
item: X-iterated-backflow-74b5
agent: Claude (thread "Refit the other electron gas entries")
status: done
claimed: 2026-12-24T07:13Z
branch: claude-heg2d-refits-20261223
---

**Plan:** The repeated-backflow state and trainer of N-09 on HEG2D/square_74_P_37_37_5 (PR #92), starting from its 58-electron weights at the same density. First a short run of the carried state and a few training steps, compared with our refit (-149824.5 ± 7.9, log X-refit-74b5). If it gains clearly, full training, crowded starts (pocket.py, crowd.py) and two full runs. 42 electrons at rs 5 and 10 (#142, #93) are next in line and get their own claims. CPU only.

**What would count as success, and as failure:** Success is an energy below the refit by more than 3 combined standard errors, with both full runs qualified and no stuck or gaining cluster. Failure is no resolved gain or a failed check.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It follows the "worth retrying" note of the N-09 log. X-iterated-backflow-58-rs1-10 keeps the 58-electron cells.
