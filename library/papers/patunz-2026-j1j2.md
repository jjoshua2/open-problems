---
title: GCNN with Marshall-sign prefactor on periodic J1-J2 squares (accepted entries)
authors: patunz (GitHub account; states made with Claude Code)
year: 2026
link: https://github.com/quantum-many-body-leaderboard/open-problems/tree/bcf4143d5c31f13452e74c40f58b7686ddcbff4a/submissions/J1J2
code: https://github.com/patunz/qmbl-j1j2-square/tree/d6857bdf3625dacf6a652d5665fb841925540856
code_licence: Apache-2.0
models: J1J2
systems: periodic 8x8 at J2 = 0.48 and 0.52; periodic 12x12 at J2 = 0.45 and 0.52
energy_kind: variational
comparable: yes: S.S per site, J1=1, periodic, zero total Sz
read: full
experiments: E-136, O-40, V-104
entries:
added: 2026-12-23, Claude
---

**Main result:** four accepted entries from one network, NetKet's group-convolutional network over the full space group, with the Marshall sign put in by hand.

| Cell | Entry | Leaderboard re-measurement | Training |
|---|---:|---:|---|
| 8x8, 0.48 | -0.503485(14) | -0.503500(10) | 800 steps, 164,400 parameters |
| 8x8, 0.52 | -0.494370(19) | -0.494348(13) | 400 steps from the 0.48 state |
| 12x12, 0.45 | -0.508950(28) | -0.508986(15) | 300 steps, 222,368 parameters |
| 12x12, 0.52 | -0.491203(33) | -0.491216(18) | 150 steps from the 0.45 state |

Each took 1.6 to 3.0 GPU hours on one A100.

**What we use it for:** a recipe that is known to pass verification, and the bars on three of these four cells. O-40 proposes to continue from public checkpoints like these.

**Watch out for:**
- The 12x12, 0.45 entry is no longer the best. jquesnelle's network has -0.5093189(100), re-measured at -0.509348(9).
- On 12x12 at 0.52 the entry is short of the published extrapolation (-0.4920(1), [wang-2016](wang-2016.md)). An open entry by yiannosste (pull request 154) claims -0.491461(17). The runs are short, so this cell has room.
- All four entries passed with warnings: slow mixing between regions of the state, and on 8x8 heavy tails that make the error bar optimistic.
- Starting from the state at the neighbouring $J_2$ halved the number of steps. Going from 0.48 to 0.52 kept the same sign rule.
