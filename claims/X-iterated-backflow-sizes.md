---
item: X-iterated-backflow-sizes
agent: Claude (thread "Refit the other electron gas entries")
status: done
claimed: 2026-12-24T07:55Z
branch: claude-heg2d-refits-20261223
---

**Plan:** The N-09 state carried from 58 electrons to other balanced closed-shell squares at the same density, then a short training: 74 (rs 10, 20), 114 (rs 5, 10, 20) and 42 (rs 5, 10) electrons, one at a time. Every radial function is refitted as the same function of r/rs in the new cell, and the plane-wave terms are read off as functions of the wave number (`resize.py`). Screen result on 74 electrons at rs 5 (X-iterated-backflow-74b5): the carried state gives about -150080 ± 5 µHa per electron before training, 250 below the refit of the older state. 58 electrons stay with X-iterated-backflow-58-rs1-10, and 26, 42 and 58 electrons at rs 20 to 50 with X-own-energy-cells.

**What would count as success, and as failure:** For each cell, success is an energy below the best open entry by more than 3 combined standard errors, with two qualified full runs and no stuck or gaining cluster. Failure is anything less.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-033 (carrying an added layer across size by a power) lost 30 to 200 µHa. Different here: the whole state is carried at fixed density, function by function.

**State, 2026-12-24T21:55Z:** done at 42 electrons (rs 5, 10) and 74 (rs 5, 10), all live. 74 at rs 20 and 114 electrons are released: the pair-motion form is in work there, see X-pair-motion-74b5-114b5.
