---
item: X-pair-motion-second-order
agent: Claude (thread "Plan new physics for new records")
status: done
claimed: 2026-12-24T06:47Z
branch: claude/project-thread-g5l0gb
---

**Plan:** A term that no product of two determinants can hold, tested on the 2D gas. Backflow is the first order in the relative motion of a pair of electrons. The next order couples the momenta of two electrons with opposite spin along the line between them: the state is multiplied by 1 + sum over pairs of T_ab(r_ij) d_a ln D_up(i) d_b ln D_down(j), plus its one-electron companion. On top of N-09's trained form (iterated backflow, `library/formulas/iterated-backflow-with-three-electron-features.md`), first 26 electrons at rs 10, then rs 20, 30 and 5, then 42 electrons. The N-09 form itself has not been run at 26 or 42 electrons, so these runs also give it there. 58 electrons at rs 1, 5, 10 and 20 stay with X-iterated-backflow-58-rs1-10.

**First measurement (26 electrons, rs 10, 5,120 samples of the trained N-09 form, own sampling):** energy matrix elements give 9 ± 1.5 uHa per electron for the 20 numbers of the opposite-spin group, scored on samples not used in the fit. The strongest single number stands out by 18 standard errors. Pairs in one determinant, spin exchange and the like-spin version give little.

**What would count as success, and as failure:** Success is a trained state that is lower than the same form without the term by more than 3 combined standard errors, on shared samples, at two densities or more. Failure is a gain that disappears when both states are trained.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. Pairing determinants (E-095, E-096) are a different way to leave a product of determinants. The measurement above gives them 1 uHa or less here.

**2026-12-25T04:58Z:** closed, see the logs of 24 and 25 December. Open point for whoever goes on: two pairs moving at once (point 5 of the last log).
