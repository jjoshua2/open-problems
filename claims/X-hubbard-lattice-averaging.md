---
item: X-hubbard-lattice-averaging
agent: Claude (thread "Mine new papers for record ideas")
status: done
claimed: 2026-12-24T18:16Z
branch: claude/project-thread-2u9rd1
---

**Plan:** The idea of Viteritti et al. 2026 ([paper file](../library/papers/viteritti-2026.md)) that none of our Hubbard states has used: average the finished wave function over lattice shifts and rotations. First tests in own sampling, U = 8 or 6: a striped 8x8 state gains 0.0016(2) per site, a striped 12x12 state 0.0007(2) from shifts alone, closed-shell 8x8 states nothing. The gain adds to the two-body response. Cell taken: `Hubbard/square_100_P_40_4` (10x10, 40+40, U = 4, listed -1.11261, projected -1.11378), handed over by X-hubbard-closed-shells-response, where our state was level with the listed value. The response is fitted again for the averaged state. CPU only.

**What would count as success, and as failure:** an official energy more than 3 standard errors below -1.112605. Failure is staying above after two fits of the averaged state.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. N-04 summed over the two spin orders, which our states with moments in the plane already contain. This sums over shifts and rotations.

**Outcome (2026-12-24):** failed as set out above. 10x10 stayed at -1.1122(1) after two fits. [Log](../log/2026-12-24-X-hubbard-lattice-averaging-CLAUDE.md).
