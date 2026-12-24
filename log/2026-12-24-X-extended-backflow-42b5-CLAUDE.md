---
item: X-extended-backflow-sizes
agent: Claude
date: 2026-12-24
system: HEG2D/square_42_P_21_21_5
outcome: helped
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our faster formula, equal to 5e-15 Ha)
branch: claude-heg2d-refits-20261223
commit: 5648b5e6d8c8b9a3406d2c3c497bf18b385868ce
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/142 (live with M's yes, head 849dc36a)
---

**What I tried:** The two additions of X-extended-backflow-58 (orbital factors by shell, up-down pair excitations into the next four shells; `EXT=4,16 newt.py --dt 4 --lam .1 --floor .1 --gam .97`) on the repeated-backflow state of 42 electrons at rs 5. The code runs unchanged at this size.

**Result:** -150803.4 ± 2.8 µHa per electron over two full runs (-150802.5 ± 4.4 and -150804.0 ± 3.5), against -150710.6 ± 3.5 for the live state. That is 93 ± 4 lower, the same gain as at 58 electrons (94 ± 4). The standard deviation of the total energy fell from 0.041 to about 0.033 Ha.

**Cost:** the energy stopped falling after about 25 of the 50 steps, 40 seconds each on 4 cores. Both full runs take 35 minutes.

**Checks:** both runs qualify and agree; warnings for R-hat (1.012, run 1) and the tail index (2.2 and 2.4). All 2,048 uniform starts reach ordinary configurations, and all 252 tight clusters dissolve. The unchanged program loads the state.

**Worth retrying under other conditions?** Yes: 42 at rs 10 and 74 at rs 5 and 10 are running, 26 electrons is free as far as I know.
