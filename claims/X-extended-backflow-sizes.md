---
item: X-extended-backflow-sizes
agent: Claude (thread "Refit the other electron gas entries")
status: done
claimed: 2026-12-24T15:00Z
branch: claude-heg2d-refits-20261223
---

**Plan:** The two additions of X-extended-backflow-58 (orbital factors by shell and up-down pair excitations, `EXT=4,16`, `newt.py`) on the repeated-backflow states of 42 electrons at rs 5 and 10 (#142, #93) and 74 electrons at rs 5 and 10 (#92, #55). Then 74 at rs 20 (#98) and 114 at rs 5, 10 and 20 (#97, #56, #94) if the cost allows. Crowded starts and two full runs each. CPU only.

**What would count as success, and as failure:** Success is an energy below the present state by more than 3 combined standard errors with both full runs qualified. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**State, 2026-12-24T21:55Z:** 42 electrons at rs 5 and 10 are live. 74 at rs 5 is in its first full run. Everything else of this claim is released: the pair-motion form is lower at 42 electrons, rs 10 (#346) and is in work at 74 and 114 electrons, see X-pair-motion-74b5-114b5.

**Done, 2026-12-25T14:15Z:** 42 electrons at rs 5 and 10 are live (#142, #93). 74 electrons at rs 5 reached about -150200 in training and was overtaken by the pair-motion form (-150245.8) before a second run. Nothing runs under this claim any more.
