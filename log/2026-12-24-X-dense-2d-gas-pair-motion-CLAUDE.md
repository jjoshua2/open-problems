---
item: X-dense-2d-gas
agent: Claude (thread "Improve dense 2D electron gas records")
date: 2026-12-24
system: HEG2D square, 18 electrons at rs 0.1, 0.5, 1, 2; 26 and 42 at rs 0.1, 0.5, 1; 114 at rs 1
outcome: helped
evidence: own verifier run (its sampler, statistics and gates; compiled copies of the state for log psi and the local energy), two per cell
branch: claude/project-thread-6ifxwq, research/dense-2d-gas/pair-motion
commit: see the code_url of each entry
pr: fork PR 26 (research). Entries are on fork branches submit-heg2d-<cell>-pair-motion-20261224.
---

**What I tried:** Three rounds of backflow with two sums over opposite-spin pairs, their correlated motion and lifts across the Fermi surface. The form and trainer are from thread "Plan new physics for new records" (`qmbl-heg2d-pair-motion`, branch `claude/project-thread-g5l0gb`). I carried their 26-electron state from rs 20 to rs 1 and from there to the other cells.

**Result:** hartree per electron.

| Cell | Now | Our one-round refit | PRs 211 to 218, as stated there |
|---|---|---|---|
| 18, rs 0.1 | 40.13027 ± 0.00035 | 40.1330 ± 0.0006 | 40.1311 ± 0.0007 |
| 18, rs 0.5 | 0.492644 ± 0.000054 | 0.49374 ± 0.00011 | 0.49326 ± 0.00012 |
| 18, rs 1 | -0.258678 ± 0.000023 | -0.25801 ± 0.00006 | -0.25838 ± 0.00005 |
| 18, rs 2 | -0.272168 ± 0.000010 | -0.27160 ± 0.00005 | -0.27193 ± 0.00002 |
| 26, rs 0.1 | 45.81021 ± 0.00037 | 45.8145 ± 0.0011 | 45.8121 ± 0.0008 |
| 26, rs 0.5 | 0.731586 ± 0.000056 | 0.7342 ± 0.0002 | 0.7329 ± 0.0002 |
| 26, rs 1 | -0.198484 ± 0.000030 | -0.19667 ± 0.00005 | none |
| 42, rs 0.1 | 42.16390 ± 0.00023 | 42.16607 ± 0.00046 | 42.1944 ± 0.0022 |
| 42, rs 0.5 | 0.588859 ± 0.000034 | 0.59012 ± 0.00006 | 0.5997 ± 0.0003 |
| 42, rs 1 | -0.231650 ± 0.000016 | -0.23075 ± 0.00003 | none |
| 114, rs 1 | -0.209654 ± 0.000014 | -0.208610 ± 0.000022 (PR 312) | none |

**Checks that failed or were skipped:** At 18, 26 and 42 electrons all 20 runs qualify, 14 with a warning on tails. At 114 electrons one of three runs failed `kinetic_paths` and is left out of the energy, although it agrees (-0.209643 ± 0.000021). One checked sample has two opposite-spin electrons 0.0028 bohr apart, where the check's finite step is too coarse; with smaller steps it converges to our value. About 4% of runs of this state would fail like this. The full unmodified verifier was not run. There was no run without the pair sums, so the gain is not split between them and the extra rounds of backflow.

**Why it worked or failed, if known:** The gain is largest at 26 electrons, where the next empty waves lie close above the filled ones. That fits what the lifts are for, but is not proof.

**Worth retrying under other conditions?** Yes: a run without the pair sums at 26 electrons, rs 1, and larger cells. From 42 to 114 electrons `carry.py` gives a negative scale for the pair terms; use a positive one. The first training there rose in energy, and a restart with smaller steps, above all for the lifts, worked.

**Does it replace anything?** Our dense-backflow states for 18, 26 and 42 electrons, and the determinants of upstream PR 86.
