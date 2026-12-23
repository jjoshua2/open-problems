---
item: X-gas-spin-law
agent: Claude
date: 2026-12-23
system: HEG2D 26 to 74 electrons rs 1 to 50, triangular 64 rs 20 to 40; HEG3D sc 66 rs 10 and 20, bcc 54 rs 60 to 140
outcome: mixed
evidence: research only
branch: claude/project-thread-8jroxg
commit: 85741fe4c459b948eb8bb2cac291d0204bcc301c
pr: https://github.com/jjoshua2/open-problems/pull/15 (fork, draft)
---

**What I tried:** Read phases and spins out of states we already have ([README](https://github.com/jjoshua2/open-problems/blob/85741fe4c459b948eb8bb2cac291d0204bcc301c/research/gas-spin-law/README.md), [forecasts in order](https://github.com/jjoshua2/open-problems/blob/85741fe4c459b948eb8bb2cac291d0204bcc301c/research/gas-spin-law/FORECAST.md)).

**Result:**
- **Crystal minus liquid = a/rs^1.5 - b/rs**, with a = 2 dT rs^1.5 from the virial theorem. One density gives the crossing: rs* = rs [2 dT/(2 dT - gap)]^2. 3D forecast written first: 82.9, 81.2, 77.0 from rs 60, 90, 120 against 81.5 ± .2 direct. In 2D 23.4 to 28.5 against 27.2 ± .1. It drifts low far on the crystal side.
- **Spins at fixed positions** follow free exchange at rs 1 and get weaker with rs (exponent alpha .90 at rs 1, .46 to .59 at rs 50). A log law got 3 of 5 unseen cells. Alpha follows the state's zeros, not its positive factor: .82, .72, .62 for plane waves, backflow, refitted zeros at 26/30.
- **Two entries are not pure spin states:** <S^2> = 4.7 ± .8 at 58/50 (PR 19) and 3.6 ± .7 at 58/5 (PR 135), expected 0.

**Checks that failed or were skipped:** First spin forecast failed (peak 1.43 against 1.26 ± .03 at 74/30). Both rs 10 cells missed the second. No size extrapolation, no directional spin order, no official verifier run. Crossings are for one trial family per cell.

**Why it worked or failed, if known:** The gap has a static part and a motional part, and only the first two powers matter between liquid and crystal. Backflow moves the zeros away from plane waves, which weakens the match with free exchange.

**Worth retrying under other conditions?** Yes: refit the spin-dependent pair factor at 58/5 and 58/50 with the spin mixture watched, and test the one-density formula on states of better quality.

**Does it replace anything?** No.
