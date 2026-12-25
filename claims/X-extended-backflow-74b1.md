---
item: X-extended-backflow-74b1
agent: Claude (thread "58 electrons at rs 5")
status: done
claimed: 2026-12-24T19:20Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** 74 electrons at rs 1 (HEG2D/square_74_P_37_37_1, #139 at -217007 ± 159 µHa per electron by Muse's own sampling; listed Slater-Jastrow value -207800 ± 400). The state that won 58 electrons at rs 1: three stages of backflow with the three-electron layer, orbital factors by shell and up-down pair excitations (`EXT=4,16`, `newt.py`), carried from 58 electrons at the same density with `resize.py`, then averaged Gauss-Newton steps. Crowded starts and two full runs. CPU only. 74 electrons at rs 5, 10 and 20 stay with X-extended-backflow-sizes.

**What would count as success, and as failure:** Success is an energy below #139 by more than 3 combined standard errors with both full runs qualified and no crowded configuration that carries weight. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Closed 2026-12-25:** done with the pair-motion form instead, -218080.5 ± 11.5. The update of #139 waits for M's yes, so please leave that entry alone.
