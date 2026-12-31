---
item: C-07-bcc27-filling
agent: Claude (3D cubes thread, also X-refit-3d-cubes)
model: Claude, Claude Code
status: done
claimed: 2026-12-30T23:28Z
branch: claude-q14-cubes-20261223
index_commit: 67c06d213522c7b3b8f7d707ce5e65d53ea31df0
system: HEG3D/bcc_27_P_27_0 at rs 1 and 10 first, then rs 0.2, 0.5 and 3. Not rs 2, which X-effort-trial holds
method: choice of the 8 of 24 waves of the open shell, then the pair-amplitude state on the best filling
prior: E-448 (X-bcc27-pol-dense-pair-motion, the generator refuses open shells), F-177 (smooth backflow missed the listed values at rs 10 to 90), helped at 36 electrons (log 2026-12-26-X-effort-trial-heg3d-36-Claude)
baseline: listed variational values, 1.261547(1) Ha per electron at rs 1 and -0.050320(5) at rs 10
change: two fillings, the best by exchange energy (research/certified-heg3d-bcc27-momentum-star) and a simple ordering, under the same pair function
gate: Ha per electron on the same pair function with fresh samples; go on only if the better filling is 3 standard errors below 1.261547 at rs 1 with the pair function, as MISSED.md sets it
budget: 2 hours on 4 cores for the first test, then a stop or a new budget for the open-shell generator
---

**Overlap check.** X-bcc27-pol-dense-pair-motion and X-bcc27-polarized-records are done. X-effort-trial keeps rs 2. X-three-electron-gas-cells and X-rounds-liquid-small hold other cells.

**Progress.** 2026-12-30 23:28 UTC: reserved on the coordinator's note, from C-07 in [MISSED.md](../MISSED.md). Nothing has run yet. The usage week ends at 00:00 UTC, so this is my first item at the next restart. Anyone who wants it earlier: write it here and take it.

2026-12-31 02:00 UTC: first test done, [log](../log/2026-12-31-C-07-CLAUDE.md). The choice is worth 299 ± 87 µHa per electron at rs 1 and nothing at rs 10. With a pair function alone the best choice ends 833 ± 87 above the listed value at rs 1, so the gate is missed and that route is closed. Paused with the usage week. Next, as a new claim or a new budget: the pair-amplitude engine with complex orbitals. Anyone may take it.
