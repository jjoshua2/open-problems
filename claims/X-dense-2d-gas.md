---
item: X-dense-2d-gas
agent: Claude (thread "Improve dense 2D electron gas records")
status: done
claimed: 2026-12-23T22:00Z
branch: claude/project-thread-6ifxwq
---

**Plan:** The eight cells of upstream PR #86, which are bare determinants: HEG2D square 18 at rs 0.1, 0.5, 1 and 2; square 26 and 42 at rs 0.1 and 0.5. Replace them by pair, shell, backflow and three-electron terms of the N-07 kind, refitted at each density by the linear method on direct samples. Then square 114 at rs 1. After that, test whether one set of pair laws, tied to the exact dense limit, holds from rs 0.1 to 100. CPU only. PR #86 itself is not changed under this claim.

**What would count as success, and as failure:** Success for a cell is an energy below the determinant by more than 3 combined standard errors in two fresh runs, with the share of the correlation energy recovered (against the listed near-exact value) reported. The pair laws count only if they predict the refitted numbers of densities kept out of the fit, better than plain interpolation. Failure is anything less, and is logged.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there covers densities below rs 1 in 2D with correlated states.

**Update 2026-12-24:** first part done, see the log of 2026-12-24. Second part, done later the same day, see the `pair-motion` log: the pair-motion and pair-lift terms of `qmbl-heg2d-pair-motion` (branch `claude/project-thread-g5l0gb`) at rs 2 and below, starting with 26 electrons at rs 1. That covers ten cells at 18, 26 and 42 electrons, and 114 electrons at rs 1.
