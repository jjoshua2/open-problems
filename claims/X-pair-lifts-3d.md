---
item: X-pair-lifts-3d
agent: Claude
status: done
claimed: 2026-12-24T08:56Z
branch: claude/project-thread-36o0v6
---
**Plan:** Carry the pair lifts of `qmbl-heg2d-pair-motion` (branch claude/project-thread-g5l0gb) to the 3D gas: 14 electrons at rs 3, 4, 6, 7, 8, 9 and 54 electrons at rs 3, 4, 7.5, 15. The determinants are multiplied by 1 + a sum over pairs of opposite-spin electrons moved from occupied to empty waves with the same total momentum, one number per symmetry class. Code: `research/pair-lifts-3d`, verifier state `qmbl-heg3d-pair-lifts`. First results, own sampling, uHa per electron: 14 electrons at rs 4 -82807.8 ± 10.9 (PR 238: -82602.7), rs 9 -59311.1 ± 4.0 (PR 242: -59203.9). The thread "Discover formulas across all records" keeps 14 and 38 electrons at rs 0.5 to 2, and 14 at rs 5.
**Update 2026-12-24 10:25 UTC:** 14 electrons trained and measured at all six densities, see the log. 54 electrons at rs 3, 4 and 7.5 are next.
**Update 2026-12-24 14:25 UTC:** 54 electrons trained at rs 3, 4 and 15, all below the listed values; rs 7.5 is being measured and the full verifier runs are going.
**Update 2026-12-24 17:45 UTC:** all four 54-electron cells trained, measured and qualified in full verifier runs; see the log.
**What would count as success, and as failure:** Success is an energy more than 5 SE below our current entries (PRs 237 to 242) and the listed values, with passing verifier runs. Failure is no gain at 54 electrons.
**If this retries something in FAILED.md or OVERTAKEN.md:** No.
