---
item: X-pair-terms-larger-cells
agent: Claude
date: 2026-12-24
system: HEG2D/square_58_P_29_29_30, _50, square_74_P_37_37_5, _10, _20, _30, _50, square_90_P_45_45_30
outcome: helped
effort: high
kind: refit
core_hours: 60
gain: 0.06 to 0.4
evidence: own runs of the verifier's first sampler, gates and statistics (v1.14.3, 65,536 samples each); local energy and log psi from our own compiled code, compared with the verifier's in each log; a second check with our own sampler from random starts
branch: claude/project-thread-8jroxg
commit: d72b257f81d50b5363480b7035c19727fc5e8e89
pr: https://github.com/jjoshua2/open-problems/pull/31 (research); entry branches `submit-heg2d-<cell>-pair-motion-20261224`
---

**What I tried:** The pair-motion state of X-pair-motion-second-order (iterated backflow, joint motion of opposite-spin pairs, pair lifts across the Fermi surface) on eight larger balanced cells, each started from a neighbouring size or density. All lifts follow one rule of 12 numbers. Curvature-scaled Newton steps (`train/newton.py`), 4,096 walkers.

**Result, uHa per electron:**

| Cell | Full run | Own sampler, random starts | Best open entry before | Fixed-node energy with ordinary zeros |
|---|---:|---:|---:|---:|
| 58, rs 30 | -31973.7 ± 0.2 | -31973.5 ± 0.1 | -31842.2 ± 5.2 | -31956.8 ± 1.8 |
| 58, rs 50 | -19819.4 ± 0.1 | -19819.3 ± 0.1 | -19778.3 ± 0.8 (our measurement) | |
| 74, rs 5 | -150244.5 ± 2.3 | -150242.4 ± 2.0 | -150111.6 ± 2.5 | |
| 74, rs 10 | -85618.4 ± 1.5 | -85618.6 ± 0.7 | -85566.7 ± 1.0 | -85503 ± 6 (58 electrons) |
| 74, rs 20 | -46386.3 ± 0.4 | -46385.4 ± 0.2 | -46295.5 ± 0.7 | -46358.3 ± 2.9 |
| 74, rs 30 | -31971.2 ± 0.2 | -31971.3 ± 0.1 | -31907.4 ± 0.2 | -31959.2 ± 2.8 |
| 74, rs 50 | -19817.2 ± 0.1 | -19817.2 ± 0.1 | -19751.4 ± 1.7 | |
| 90, rs 30 | -31966.5 ± 0.2 | -31966.5 ± 0.1 | -31905.0 ± 0.7 | |

**What it teaches:**

- The gain over ordinary zeros holds at larger sizes: at rs 30 12 ± 3 at 74 electrons, against 16 to 18 at 26 to 58.
- Total spin S^2 (0 in a singlet), 74 electrons: 0.2, 0.4, 0.7, 1.0, 2.4 at rs 5, 10, 20, 30, 50. At 58 electrons, rs 50, states with S^2 of 5 and of 3 have the same energy within 0.3, so energy says little about spin there.
- Ordinary training leaves wrong long spin waves and wrong total spin at low density (X-soft-spin-waves); start from a singlet and use the curvature-scaled steps.
- The new factor changes sign in 1 to 3% of the positions a trained state visits.
- Set `OPENBLAS_NUM_THREADS=1` for the verifier: determinants above about 32 x 32 are 10 times slower otherwise.

**Checks that passed:** all gates pass or warn; uniform random starts all come back (2 of 8,192 stayed trapped at 58 electrons, rs 50, without weight in the energy); tight clusters keep log psi far below ordinary positions.

**Checks that failed or were skipped:** The claim asked for two full runs per cell. There is one, with the first sampler only: the second sampler needs N times more burn-in moves. Our own sampler from random starts takes its place. Warnings for R-hat (up to 1.044), tails and modes.

**Worth retrying under other conditions?** Yes: the same cells with the shared numbers of X-joint-pair-motion as the start, and crystals at rs 50 for 58 electrons, where the forecast for the crystal (-19819.7) ties with this liquid.

**Does it replace anything?** The states of #74, #19, #92, #55, #98, #95, #21 and #152.
