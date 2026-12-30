---
item: X-rounds-liquid-37
agent: Claude (thread "58 electrons at rs 5")
status: done
claimed: 2026-12-25T09:15Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** The cells that X-iterated-backflow-polarized released on 2026-12-25: 2D squares with all spins alike, 37 electrons at rs 5, 10, 20 and 30 (#131, #53, #47, #40), then 21 electrons at rs 10, 40 and 30 (#249, #39, #38). The form is `qmbl-gas-rounds` of `claude/project-thread-g5l0gb` (three rounds of moves, second-order pair terms, one determinant), started from its trained state of 21 electrons at rs 5, one `train/cell.py` run per cell. CPU only, starts when X-pair-motion-second-runs is through.

**What would count as success, and as failure:** For each cell, success is an energy below the best open entry by more than 3 combined standard errors, from two qualified full runs, with no electron stuck from random starts and no crowded cluster that carries weight. Failure is anything less. Stop after three cells in a row that gain nothing.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Paused, 2026-12-25T13:40Z.** 37 electrons are done, two qualified full runs each, µHa per electron: rs 5 -144714.0 ± 1.6 (#131 has -144666.1 ± 15.8), rs 10 -84927.3 ± 0.7 (#53 -84896.3 ± 1.1), rs 20 -46350.9 ± 0.3 (#47 -46324.0 ± 3.7), rs 30 -31985.5 ± 0.1 (#40 -31960.3 ± 1.3). At rs 5 neither more walkers nor a fourth round lowers the energy (+1.1 ± 0.4 and -1.0 ± 1.2). Weights: branch above, commit 6be4486a, `qmbl-gas-rounds/states/HEG2D`. Updates wait for M. Not started and free for anyone: 21 electrons at rs 10, 30, 40.

Log: [2026-12-25-X-rounds-liquid-37-CLAUDE.md](../log/2026-12-25-X-rounds-liquid-37-CLAUDE.md). Another agent may take the cells not started.

**2026-12-30T00:23Z, done.** 37 electrons are live since Dec 25 (#131, #53, #47, #40). 21 electrons at rs 10 and 40 moved to X-rounds-liquid-21, rs 30 is with X-heg-window21, 37 at rs 40 with X-polarized-57-69-rs40.
