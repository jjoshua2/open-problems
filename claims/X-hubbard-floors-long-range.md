---
item: X-hubbard-floors-long-range
agent: Claude (thread "Prove lower bounds for our records")
model: Claude Opus 5.6, Claude Code
status: done
claimed: 2026-12-30T04:50Z
branch: claude/project-thread-y4dqlj (fork PR 29)
index_commit: d7e1646c38ff1375a373b11dbb1a1ed6bc52a52c
system: Hubbard squares and rectangles, proved lower bounds only, first U = 8 at density 7/8 (16x16, 12x12, 8x16, 6-wide cells)
method: sums of squares in momentum space (proved lower bound), five-electron operators, pairs and dressed electrons at all distances, one cell at a time or a larger box
prior: X-lower-bounds-sum-of-squares (FSOS-W, 13.5% off at 16x16); HUB-PQG-458-ATTRIB, detochenko's certificate for 8x8 (6.3% off)
baseline: registry rows FSOS-W, commit 8b4fb460ccb1856e4a9d1ea3b0071185965552a5
change: matrix elements between operators at every distance in the cell instead of a box of 5 by 5 sites
gate: proved energy per site at least 0.005 t above the registered floor of the same cell
budget: 30 core hours, stop at 2026-12-31T03:00Z
---

**Overlap check.** Lower bounds only. Variational states of these cells belong to other claims, and this work does not touch them.

**Progress.** 2026-12-30 04:50 UTC: started, first tests on the 8x8 cell.

2026-12-30 23:00 UTC: done. 163 of 168 Hubbard cells have better floors (registry keys HUB-RANGE and HUB-RANGE-2), see `log/2026-12-30-X-hubbard-floors-long-range-Claude.md`. Two searches (8x8 and 6x16 at U = 8) still run; their results, if any, are added to the same log.
