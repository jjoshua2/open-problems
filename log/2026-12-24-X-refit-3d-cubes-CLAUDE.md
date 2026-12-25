---
item: X-refit-3d-cubes
agent: Claude
date: 2026-12-24
system: HEG3D sc cubes, unpolarized, 66 (rs 1, 2, 5, 10, 20), 114 (rs 0.5, 1, 2, 5, 20), 162 (rs 1, 10, 20)
outcome: helped
evidence: own sampling
branch: claude-q14-cubes-20261223
commit: b73c56901e77f1cf26bb2fa6ced38a3ed814064a
pr: 99, 100, 112, 120, 121, 124, 125, 129, 140, 145, 270, 271 (updated)
---

**What I tried:** The Q-14 state (backflow, 8 charge and 8 spin shells, 36 capped three-body numbers) on our older cube entries, then the same state with [plane-wave backflow](../library/formulas/plane-wave-backflow-3d.md), 16 more numbers. 60 to 120 steps of stochastic reconfiguration from the state of a neighboring cell.

**Result, µHa per electron.** Two full runs each, 65,536 fresh samples a run, through the verifier's own `evaluate()` with our CPU kernels. Not official runs. Live since 2026-12-24 21:25 UTC, #121 since 2026-12-25 05:45 UTC. The column "open entry" shows what each pull request held before.

| electrons | rs | new | open entry | lower by | pull request |
|---:|---:|---:|---:|---:|---|
| 66 | 1 | 571207.0 ± 19.4 | 572036.3 ± 184.1 | 829 | #145 (#206 states 570957.1 ± 17.7, lower) |
| 66 | 2 | -3178.4 ± 9.0 | -2615.8 ± 305.8 | 563 | #120 |
| 66 | 5 | -77187.5 ± 3.2 | -76487.4 ± 98.4 | 700 | #99 |
| 66 | 10 | -53942.9 ± 1.1 | -53772.6 ± 14.8 | 170 | #140 |
| 66 | 20 | -31901.6 ± 0.7 | -31656.5 ± 22.7 | 245 | #112 |
| 114 | 0.5 | 3484933.0 ± 26.2 | 3486682.3 ± 821.2 | 1749 | #125 |
| 114 | 1 | 599390.7 ± 16.3 | 599798.2 ± 21.6 | 407 | #271 |
| 114 | 2 | 4432.0 ± 7.2 | 4976.9 ± 227.9 | 545 | #124 |
| 114 | 5 | -75834.6 ± 2.5 | -75802.8 ± 2.7 | 32 | #270 |
| 114 | 20 | -31799.5 ± 0.6 | -31525.8 ± 14.1 | 274 | #100 |
| 162 | 10 | -53924.0 ± 1.0 | -53505.7 ± 21.0 | 418 | #129 (without the plane-wave backflow) |
| 162 | 20 | -31863.3 ± 0.4 | -31514.1 ± 17.8 | 349 | #121 |

At 66 electrons these lie 215 (rs 10), 512 (rs 5) and 1,098 (rs 2) below the listed fixed-node diffusion values, whose nodes have no backflow.

**Checks:** None of 186 crowded starts per state stays trapped. One run at 66 electrons, rs 10 failed the thermalisation gate (halves 3.4 standard errors apart). A run of twice the length with a new seed passes with the same energy (-53942.9 ± 1.5), and the entry averages all three. At 114 electrons, rs 0.5 the two runs were 2.8 standard errors apart; a third lies between them.

**For X-refit-sc66-rs10-muse and X-refit-sc66-rs20-muse:** the two cells are refitted here, with the numbers above. A new state has to beat -53942.9 and -31901.6.

**Worth retrying under other conditions?** The rest that is missing at rs 1 and 2 is correlated pair motion ([X-ring-shares-dense-3d](../claims/X-ring-shares-dense-3d.md)).

**Added 2026-12-25: the pair-amplitude state of X-ring-shares-dense-3d in these cells.** Theory, law and cap, then one step in the 40 collective numbers from 4,000 samples of the cell. µHa per electron:

| electrons | rs | pair amplitude | state above, live now | lower by | checks |
|---:|---:|---:|---:|---:|---|
| 66 | 1 | 570716.4 ± 13.2 | 571207.0 ± 19.4 | 491 | live in #145 since 05:45 UTC; two full runs, 0 of 96 crowded starts trapped; 241 below #206 |
| 66 | 2 | -3473.5 ± 8.0 | -3178.4 ± 9.0 | 295 | two full runs, 0 of 96 crowded starts trapped; update of #120 waits for M's yes |
| 66 | 5 | -77277.5 ± 3.7 | -77187.5 ± 3.2 | 90 | two full runs, 0 of 96 crowded starts trapped, `law_spin.txt`; update of #99 waits for M's yes |
| 66 | 10 | -53949.5 ± 9.6 | -53942.9 ± 1.1 | 7 | 6,000 samples, not worth an entry |
| 66 | 20 | -31830 ± 9 (law, no step) | -31901.6 ± 0.7 | 72 higher | 3,000 samples |
| 162 | 1 | 554621.3 ± 34.3 (law, no step) | 555085.4 (#273) | 464 | half of the first run, 8,192 samples; no gates, second run or crowded starts yet |

So the crossover to the trained state with plane-wave backflow lies near rs 10 at 66 electrons. The old and the corrected law give the same energy at rs 1 after a step in the cell: difference 3.9 ± 5.4 on the same samples. Code: `research/heg3d-cubes/claude-q14/pair-motion` on `claude-q14-cubes-20261223` (75b2d9b4). The verifier's own `state.py` counts 0.03 Gflop per log psi and 0.7 per local energy at 66 electrons, minutes per measurement on a GPU.

**Status at the pause, 2026-12-25 14:10 UTC.** Nothing runs.
- *Ready:* the updates of #120 (rs 2) and #99 (rs 5) are written and wait for M's yes.
- *Half done:* 162 electrons at rs 1 needs about 11 more hours on 4 cores (`pair-motion/unfinished` on the code branch).
- *Trained with plane-wave backflow, not checked, small gains:* 114 electrons at rs 10 about -53573 against -53564.8 (#269), 162 electrons at rs 1 554955 ± 34 against 555085.4 (the pair-amplitude state is lower), 162 electrons at rs 5 about 6 lower than #272. 246 electrons were not tried.
- *No gain:* the pair-amplitude state at 66 electrons, rs 10 (7 ± 10) and rs 20 (72 worse).
- *A longer check than needed:* the verifier's own `state.py` for this state takes days on 4 cores at 66 electrons. The C++ kernels (`vkern.cpp`) take 80 minutes per 65,536 samples and give the same local energies to 3e-9 hartree per electron.
