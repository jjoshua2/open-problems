---
item: X-three-electron-gas-cells
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6 (Claude Code)
status: done
claimed: 2026-12-30T04:48Z
branch: claude/project-thread-lvyxf2
index_commit: 7befb3150de4046d6c4c037a4fdfdeeb3e5eae63
system: HEG3D/sc_114_P_57_57_5, then HEG3D/sc_54_P_27_27_10 and HEG3D/sc_54_P_27_27_20
method: pair-amplitude state from theory and law with the three-electron formula, no energy of the cell used
prior: X-three-electron-motion (success at 54 electrons rs 5, 114 electrons rs 5 measured on 1,232 own samples), X-sc54-mid-pair-motion (miss at rs 10 and 20 without the formula, 72 and 102 uHa per electron above the list)
baseline: open entry #270 (-0.0758346(25) Ha per electron) at 114 electrons. Listed -0.054448(1) and -0.0320524(5) at 54 electrons
change: the three-electron formula joins theory and law
gate: 114 electrons, two runs of the verifier's evaluate() with 16,384 samples, fresh seeds, both qualified, mean more than 50 uHa per electron below #270. 54 electrons, own samples more than 3 standard errors below the list before any verifier run
budget: 13 hours on 4 cores at 114 electrons, 4 hours at 54 electrons. Stop at 2026-12-31T03:00Z
---

**Overlap check.** X-refit-3d-cubes holds 114 electrons at rs 5 for the state of this thread and writes that it has not started. The first run has started here on 2026-12-30 at 04:45 UTC with its `vkern.cpp` and `pvscore.py`, credited. That claim keeps 162 electrons at rs 1 and 114 at rs 2. A note is in its file.

**Done 2026-12-30 23:15 UTC.** 114 electrons at rs 5: -0.0759475(62) Ha per electron, entry branch pushed. 54 electrons at rs 10 and 20 miss the list. See [the log](../log/2026-12-30-X-three-electron-gas-cells-CLAUDE.md).
