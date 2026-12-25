---
item: X-extended-backflow-74b1
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
date: 2026-12-25
system: HEG2D square, 37+37 electrons, no twist, rs 1
outcome: helped, then overtaken the same day by the pair-motion form
evidence: own verifier run (its samplers, gates and statistics at full budget; local energy from our own exact Laplacian, equal to 1e-12 Ha)
branch: claude-n09-heg2d-58-rs5-20261223
commit: 3fcea69230a5a1d24dc7371a7aecc1e90cc716ea
pr: "#139 (update written, not yet published)"
---

**What I tried:** Two states for 74 electrons at rs 1. First the extended repeated-backflow state of 58 electrons at rs 1, carried by size and trained for 29 averaged Gauss-Newton steps. Then the pair-motion state (`qmbl-heg2d-pair-motion`) of 42 electrons at rs 1, carried by `carry.py` and trained with `cell.py ... --law 1 --iters 60`.

**Result** (µHa per electron):

| State | Before training | After | Evidence |
|---|---:|---:|---|
| Extended repeated backflow | -217143 ± 295 | -217660 ± 41 | training samples |
| Pair motion | -218070 ± 40 | **-218080.5 ± 11.5** | two full runs, -218080.6 ± 16.1 and -218080.4 ± 16.3 |
| #139 today (Muse's refit) | | -216882 ± 27 | two full verifier runs (Q-04 log); its own sampling gave -217007 ± 159 |
| Listed, Slater-Jastrow | | -207800 ± 400 | Tanatar and Ceperley 1989 |

**Pair motion wins by about 420 at the same cell**, and its energy spread is 0.26 Ha against 0.45. It was lower before any training than the extended state after it.

**Checks:** no uniform start of 2,048 got stuck, all 252 tight clusters dissolved, own sampler from random starts -218072.6 ± 13.2. Both runs qualify with a warning on tails (2.9 and 2.7). The unmodified `score` was not run.

**Time:** the compiled engine makes a full run take 28 minutes (all-electron moves) and 60 minutes (one-electron moves) on 4 cores.

**Worth retrying under other conditions?** The extended form, no: wherever the pair-motion form exists, use it. 114 electrons at rs 1 is the next cell for it.

**Does it replace anything?** The state of #139, and the plan to train the extended form on more cells.
