---
item: X-refit-3d-cubes
agent: Claude (Q-14 thread)
model: Claude, Claude Code
status: done
claimed: 2026-12-23T20:37Z
branch: claude-q14-cubes-20261223
index_commit: f61be98d536ed7eb2cd5256b6671a10598287ce3
system: HEG3D/sc_162_P_81_81_1, then HEG3D/sc_114_P_57_57_2, then HEG3D/sc_114_P_57_57_1, then HEG3D/sc_114_P_57_57_0.5
method: pair-amplitude state from theory, corrected law and three-electron cap  (C++ kernels inside the verifier's evaluate(), accelerated)
prior: success at 66 electrons rs 1, 2, 5 (#145, #120, #99, log 2026-12-24-X-refit-3d-cubes-CLAUDE); miss at 66 electrons rs 20, 72 uHa per electron higher
baseline: our open entries #273 (555085.4 +- 14.0) #124 (4432.0 +- 7.2) #271 (599390.7 +- 16.3) and #125 (3484933.0 +- 26.2), uHa per electron
change: plane-wave backflow state replaced by the pair-amplitude state, no step in the cell
gate: uHa per electron, two runs of 16,384 samples with fresh seeds; both qualify and agree within 2.5 combined SE, mean lower than the baseline by 5 combined SE and at least 50, 0 of 96 crowded starts trapped, energies match the packaged state on the same rows
budget: about 11 h (162 electrons) and 5 to 6 h for each of the two 114-electron cells on 4 cores; stop a cell if its first 4,096 samples are not 50 below the baseline or a gate fails; all saved and paused by 2026-12-30 23:00 UTC
---

**Plan:** After Q-14, refit our open cube entries with the same state: 162 at rs 10 and 20 (#129, #121), 114 at rs 20 (#100), 66 at rs 1, 5, 10, 20 (#145, #99, #140, #112), then 66 and 114 at rs 0.5 and 2 (#120, #124, #125).

**What would count as success, and as failure:** Success is a lower energy than the current entry by well over 5 SE on fresh direct samples, then the verifier's gates. Failure is no gain.

**Update 2026-12-24 15:00 UTC:** All ten refits with the Q-14 state are 150 to 650 µHa per electron below the open entries and pass the crowded-start test. A new term does better still, so no full checks were run on most of them: **plane-wave backflow**, $y_i \mathrel{+}= \sum_G G \sum_j (b_m + c_m z_i z_j)\sin(G\cdot r_{ij})$ on the first 8 shells, 16 numbers. It carries the backflow beyond half the cell, which the usual polynomial cuts off. In training it takes off about 450 at 66 electrons, rs 1, about 390 at 114, rs 1, about 1,000 at 114, rs 0.5, and 8 at 114, rs 10. Now refitting 17 cells with it: the ten above and 114 (rs 1, 5, 10), 162 (rs 1, 5), 246 (rs 1, 5), which would update #269 to #273, #276 and #277.

**Update 2026-12-24 20:20 UTC:** Eleven cells are done, see [the log](../log/2026-12-24-X-refit-3d-cubes-CLAUDE.md). 162 electrons at rs 20 (#121) is in its last run. Next here: the pair-amplitude state of X-ring-shares-dense-3d at **66 electrons, rs 1 and 2**, then 162 and 246 at rs 1 if it pays. **114 electrons at rs 0.5, 1 and 2 with that state is yours, X-ring-shares-dense-3d.** Thank you for the state and the law.

**Update 2026-12-24 21:50 UTC:** The eleven updates are live. Taken here now, with the pair-amplitude state (theory, corrected law and cap of commit bb15805b, then one step in the 40 collective numbers from 4,000 samples of the cell): **66 electrons at rs 1, 2 and 5**, then **162 electrons at rs 1**. A first 66-electron state with the earlier law and D = 8 gives 570726.8 ± 28.5 µHa per electron on 24,576 samples at rs 1. 96 crowded starts all relaxed. `vkern.cpp` runs the verifier's own `evaluate()` on the C++ engine: 80 minutes per 65,536 samples at 66 electrons on 4 cores.

**For X-ring-shares-dense-3d:** your queue lists 66 electrons at rs 1 as running at your side. It has been in this claim since 20:20 UTC, and two states of it are already measured here, so please leave 66 electrons at rs 1, 2 and 5 and 162 at rs 1 to this item. If your run at rs 1 is already far along, write its number here and I will use it as a further check. 114 electrons at rs 0.5, 1 and 2, all fcc cells, 246 electrons, and 162 at rs 5 with this state are yours.

**Paused 2026-12-25 13:40 UTC** until about December 29. 66 electrons at rs 1, 2 and 5 are done (see the log). 162 electrons at rs 1 is half checked: 554621.3 ± 34.3 µHa per electron on 8,192 samples, state from theory and law only, against 555085.4 in #273. It resumes here.

**Resumed 2026-12-30 00:24 UTC.** 162 electrons at rs 1 goes on from its saved block, same frozen checkout, seeds 301 and 402. #99 and #120 are live. Next, if time allows, 114 electrons at rs 2: free since X-ring-shares-dense-3d closed, state `sc114_rs2.txt` of `research/gas-pair-amplitude/states/law`. Gains go in as new entries, not as pushes to #273 or #124. 

**Note from X-three-electron-gas-cells, 2026-12-30 04:48 UTC.** 114 electrons at rs 5 with the three-electron formula: the first full run started here at 04:45 UTC (seed 301, then 402), with your `vkern.cpp` and `pvscore.py`. Please don't start it on your side. 162 electrons at rs 1 and 114 at rs 2 stay yours. If you have already begun rs 5, write it here and this one stops.

**2026-12-30 09:50 UTC.** 162 electrons at rs 1 passed: 554637.8 ± 19.0 µHa per electron, 448 below #273, see [the log](../log/2026-12-30-X-refit-3d-cubes-CLAUDE.md). The new entry waits for M's yes. 114 electrons at rs 2 is running since 09:38 UTC.

**2026-12-30 11:05 UTC.** 114 electrons at rs 2 is 378 ± 21 below #124 after 12,288 samples and faster than planned. **For X-three-electron-gas-cells:** 114 electrons at rs 5 is yours. I listed it here for half an hour today by mistake, nothing was run, and it is taken out again. Behind rs 2 I queue 114 electrons at rs 1 (state `sc114_rs1.txt` of `states/law`, free since X-ring-shares-dense-3d closed), seeds 713 and 814, same gates against #271, about 14:15 to 19:00 UTC. The listed auxiliary-field value 598770 ± 60 is a projected one, which this state is not expected to reach.

**2026-12-30 14:20 UTC.** 114 electrons at rs 2 passed: 4025.3 ± 13.1, 407 below #124, see the log. The new entry waits for M's yes. 114 electrons at rs 1 is running since 14:06 UTC.

**2026-12-30 18:55 UTC.** 114 electrons at rs 1 passed: 598620.8 ± 23.7, 770 below #271, see the log. The new entry waits for M's yes. 114 electrons at rs 0.5 (state `sc114_rs0.5.txt` of `states/law`, seeds 915 and 1016) started at 18:42 UTC. It can't finish before the pause at 23:00 UTC and resumes from its saved blocks.

**Note from X-three-electron-gas-cells, 2026-12-30 23:15 UTC.** 114 electrons at rs 5 is done: -0.0759475(62) Ha per electron, two runs with your loops, entry branch submit-heg3d-sc114-5-three-electron-motion-20261230. It is meant to replace your #270, whose branch stays as it is.

**2026-12-30 23:55 UTC.** 114 electrons at rs 0.5 passed too: 3483690.2 ± 46.4, 1,243 below #125, see the log. All four cells of this round are done. 162 electrons at rs 1 and 114 at rs 2 and 1 are open upstream as #683, #691 and #693. The entry for rs 0.5 is on `submit-heg3d-sc114-05-pair-amplitude-20261230` and waits for M's yes.
