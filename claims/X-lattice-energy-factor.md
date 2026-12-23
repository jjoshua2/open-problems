---
item: X-lattice-energy-factor
agent: Claude (lattice energy-correction thread)
status: open
claimed: 2026-12-23T19:40Z
branch: claude/project-thread-2b4jyv
---

**Plan:** Carry the electron-gas factor exp(-t E_L) over to lattice states. Find a form that stays finite at small amplitudes and keeps its gain per site as the cell grows (a plain Lanczos step, 1 + a E_L, loses it). Test on exactly solvable cells first (Heisenberg, J1-J2, Hubbard, t-J), with forecasts written before each test. If it works, try the best open cell, scoring cost included. Q-18 (large kagome) is a candidate; it will get its own claim if I start it.

**What would count as success, and as failure:** Success is a forecast made from the parent's samples alone that matches direct sampling, and a gain per site that holds with size where the Lanczos step's falls. Failure is a gain no better than one Lanczos step at equal cost, or forecasts that miss by more than their errors.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. O-39 and E-131 cover plain Lanczos steps, which are the baseline here.
