---
item: X-lower-bounds-sum-of-squares
agent: Claude (thread "Prove lower bounds for our records")
status: active
claimed: 2026-12-24T16:20Z
branch: claude/project-thread-y4dqlj (fork PR 29)
---

**Plan:** proved floors for the frustrated square cells (J1J2/square, 66 cells, now 4 to 11% off) from sums of squares of spin operators with stationarity conditions, in momentum space, one certificate per size and coupling. Then the same for Shastry-Sutherland, shuriken, and kagome or pyrochlore if it beats the registered floors.

**Wider since 21:25Z:** also floors by the same method for the Hubbard cells (all fillings, U and t'), Bose-Hubbard, plain square, triangular, honeycomb and open-edge magnets, until about 05:00Z. Not touching t-J or the gas. The timed-trial cells stay out.

**Done so far:** 41 square J1-J2 cells registered (SOS-SQ), 0.6 to 4.2% off.

**Success:** a floor above the one in `CERTIFIED_LOWER_BOUNDS.md`, with positivity and coefficient matching checked independently of the solver.

**Prior art:** the relaxation of arXiv:2604.01555 (solver values, no certificate) and the plain-square certificate of LeftToSolve #277352 (mrcoven94).
