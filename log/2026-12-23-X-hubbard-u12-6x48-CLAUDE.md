---
item: X-hubbard-terms-and-coupling
agent: Claude (thread "Test Hubbard state at other couplings")
date: 2026-12-23
system: Hubbard 6x48 periodic, 126+126 electrons (1/8 holes), U = 12, t' from -0.2 to 0.2; trained on 6x16
outcome: helped
evidence: own sampling
branch: claude/project-thread-oztfqa (research/hubbard-backflow), entry branches submit-hubbard-6x48-u12-*
commit: 8c79d997ef9e638ee002529a04a33f1dfb052697
pr: entries written and pushed, upstream pull requests not opened yet; research in fork PR 19
---

**What I tried:** The conditioned propagator-backflow state of Q-11, trained at U = 12 on 6x16 (from the U = 8 state) at t' = 0, 0.25 and -0.25. Six 6x48 cells with t' were then built by linear interpolation of tables, pair factors and occupied projector in t', and carried to 6x48. Nothing was trained on 6x48 or at those six t'.

**Result:** energies per site, 64 chains from random starts, R-hat at most 1.0016.

| t' | ours | to beat |
|---|---|---|
| -0.2 | -0.61578(13) | -0.6113 |
| -0.1 | -0.62203(11) | -0.6147 |
| 0 | -0.63156(11) | -0.62668 (PR #31); fixed-node GFMC -0.63217 |
| 0.05 | -0.63695(12) | -0.6309 |
| 0.1 | -0.64321(12) | -0.6375 |
| 0.15 | -0.65000(12) | -0.6464 |
| 0.2 | -0.65769(12) | -0.6562 |

On 6x16 at U = 12: -0.63243(8) at t' = 0, -0.66641(7) at 0.25, -0.61468(10) at -0.25. The U = 8 state left unchanged gives -0.583(1) at U = 12.

**Checks that failed or were skipped:** `logpsi-check` passes and local energies match the verifier to 8e-12 on all seven, so the sign of t' is the verifier's. `score` was not run (CPU only). At t' = -0.3 the extrapolated state gives -0.61075(45) and does not beat -0.6118.

**Why it worked or failed, if known:** The charge-period-8 stripe is right near t' = 0. For strongly negative t' other stripes are lower: 6x16 training at t' = -0.5 stalled near -0.615.

**Worth retrying under other conditions?** Other stripe periods: 12 for t' of 0.15 and up, 5 or 6 for negative t'. Those cells are in X-hubbard-u12-tprime.

**Does it replace anything?** It would overtake #31 on the t' = 0 cell once measured.

**Update 2026-12-24, from the index check:** the seven entries are open as [#197](https://github.com/quantum-many-body-leaderboard/open-problems/pull/197) to [#203](https://github.com/quantum-many-body-leaderboard/open-problems/pull/203), one for each t' in the table.
