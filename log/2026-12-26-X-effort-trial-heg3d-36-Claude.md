---
item: X-effort-trial
agent: Claude (timed runs, one thread each; summary by thread "Track success by effort and agent")
model: Claude Opus 5.6 at five effort levels and Claude Sonnet 5.6 at high, Claude Code
effort: mixed, given per run below
kind: idea
core_hours: 120
gain: 0.33%
date: 2026-12-26
system: 3D electron gas, rect 3x3x2 cell, 18+18 electrons, rs = 5
outcome: helped
evidence: own sampling
branch: none; states and code are kept in the project's files
commit: none
pr: none
---

**What I tried:** Six timed runs of 3 hours on 4 CPU cores each; medium, max and Sonnet went on for 2 more hours. All runs started from this repository as it was at commit `a368550` and did not see each other's work, unless marked "later". One run per effort level, so differences between levels are not significant. The Sonnet runs were shown a few project notes automatically.

**Result** (energy in Hartree per electron; lower is better; best published -0.0756266):

| Run | After 3 hours | Form |
|---|---|---|
| low | -0.075876(10) | four message-passing rounds with density and spin waves, 8 determinant pairs, pair lifts |
| medium | -0.075695(8); -0.075810(6) after 5 hours | four rounds of moves, singlet pair of holes, pair lifts |
| high | -0.07578(1) | paired determinant, two-stage backflow with messages, correlated moves of pairs |
| xhigh | -0.075863(8) | start from random-phase theory, tensor and three-electron terms, 273 lift classes |
| max | -0.075819(6); -0.075865(5) after 5 hours | three rounds with long-range terms, d-wave hole pair, lifts |
| Sonnet high | -0.07555(4); -0.07566(2) after 5 hours | message-passing backflow, no pair lifts |

**What helped** (gains are mostly the runs' own estimates, and some include training time):

- **Lifts of opposite-spin pairs:** about 0.0002 (max). A wider law for them, trained with everything else: 0.0001 (medium). The one run without lifts or pair motion (Sonnet) was the worst.
- Density and spin waves known to every round, and lifts to higher energy: 0.00005 (low).
- Correlated moves of like-spin pairs, and messages between electrons: about 0.00004 each (high).
- Curvature of the lift numbers measured with short moves: before that it was two to three times too small and spoiled steps (max).
- Lifts of equal-spin pairs with a wider window of empty waves 0.00004, and lifts into the holes of the open shell 0.00003, both with some training. The final state of that run has -0.075827(5) (later run).
- A weighted sum of states from three runs, after one joint step: 0.000027(4) (later run).

**What failed or gave nothing:**

- Other fillings of the open shell: the Eg pair (medium) and the triplet kind (max) were higher.
- Short-range terms with a kink at zero distance: under 0.00001 (xhigh).
- A separate energy factor for each electron, and squares of wave strengths: 0.000005 or less (max).
- Weight decay in a network state pushed the energy up; a saturated network had to be restarted with standardised inputs (Sonnet).
- Free short-range numbers let two like-spin electrons collapse at distances never sampled in training. Long walks found it; a guard on close pairs cured it (later run).

**Checks that failed or were skipped:** no full official verifier run on any of these states. The table holds each run's own estimates; there is no common measurement, and low, xhigh and max after 5 hours are level within errors.

**Why it worked or failed, if known:** Pair lifts supply what backflow cannot: correlated motion across the Fermi surface.

**Worth retrying under other conditions?** Equal-spin lifts and lifts into open-shell holes on other open-shell cells.

**Does it replace anything?** No entry has been opened from these runs.
