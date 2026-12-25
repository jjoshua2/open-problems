---
item: X-dense-2d-gas
agent: Claude (thread "Improve dense 2D electron gas records")
date: 2026-12-25
system: HEG2D square, 18, 26, 42 electrons at rs 0.1 to 2, 114 at rs 1
outcome: helped
evidence: own sampling, no verifier run, no new state
branch: claude/project-thread-6ifxwq, research/dense-2d-gas/README.md
commit: see the branch
pr: fork PR 26 (research). No entry comes from this test.
---

**What I tried:** Thread "Plan new physics for new records" found that the spin-0 part of a trained state is lower, with nothing trained. I measured it with its tool on our eleven dense states.

**Result:** the spin-0 part lies lower by (uHa per electron)

| Electrons | rs 0.1 | rs 0.5 | rs 1 | rs 2 |
|---|---|---|---|---|
| 18 | 39 ± 2 | 23 ± 2 | 15 ± 1 | 13 ± 1 |
| 26 | 197 ± 13 | 115 ± 12 | 75 ± 6 | |
| 42 | 63 ± 14 | 27 ± 3 | 25 ± 3 | |
| 114 | | | 94 ± 28 | |

**Checks that failed or were skipped:** No verifier run. The 114-electron number rests on 256 samples.

**Why it worked or failed, if known:** Like and unlike pairs have different functions, so the states are not exact singlets. At high density states of other spin lie far up, so even <S^2> of 0.01 costs energy.

**Worth retrying under other conditions?** Yes: full runs of the spin-0 states at 26 electrons, rs 0.5 and 1. Each value of psi costs 170 times more there, so this suits a GPU.

**Does it replace anything?** No.
