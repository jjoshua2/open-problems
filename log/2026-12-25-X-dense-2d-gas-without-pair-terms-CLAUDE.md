---
item: X-dense-2d-gas
agent: Claude (thread "Improve dense 2D electron gas records")
date: 2026-12-25
system: HEG2D square, 18, 26 and 42 electrons, rs 1
outcome: helped
evidence: own verifier run (its sampler, statistics and gates; compiled copies of the state for log psi and the local energy), two per state
branch: claude/project-thread-6ifxwq, research/dense-2d-gas/pair-terms-test
commit: see the branch
pr: fork PR 26 (research). No entry comes from this test.
---

**What I tried:** Our best states have iterated backflow and two sums over opposite-spin pairs, joint motion and lifts. I took the lifts or both sums out of the trained states, trained 300 more steps the same way and measured again.

**Result:** gains in mHa per electron, in the order the terms are added.

| Electrons | More backflow rounds | + joint motion | + lifts | Ring theory: joint motion, rest |
|---|---|---|---|---|
| 18 | 0.22 ± 0.07 | 0.31 ± 0.05 | 0.13 ± 0.03 | 0.73, 0.18 |
| 26 | 0.56 ± 0.07 | 0.48 ± 0.06 | 0.77 ± 0.04 | 1.27, 0.69 |
| 42 | 0.47 ± 0.04 | 0.28 ± 0.03 | 0.15 ± 0.03 | 0.86, 0.28 |

The pair terms give half to two thirds of the gain over our one-round states. The lifts matter most at 26 electrons, where the next empty waves lie close above the filled ones. Ring theory gets that outlier right, but its joint-motion numbers are 2.4 to 3.1 times too large for these states.

**Checks that failed or were skipped:** Both forecasts, saved before the runs, missed: 0.78 mHa for both terms at 26 electrons (found 1.26 ± 0.05), and 0.53 and 0.6 at 42 (found 0.43 ± 0.03). One of 16 runs failed `kinetic_estimators`, because it met few of the rare samples near the zeros. A third seed passes and replaces it. There was no control run at 42 electrons and no state with lifts alone.

**Why it worked or failed, if known:** Iterated backflow with three-electron features may already do part of what the theory gives to joint motion. Not tested.

**Worth retrying under other conditions?** Yes: the same at rs 5 and 10, where the theory's shares differ, and one round of backflow with the pair terms.

**Does it replace anything?** It answers the open question in the pair-motion log of 2026-12-24.
