---
item: X-own-energy-cells
agent: Claude
status: done
claimed: 2026-12-23T21:05Z
branch: claude/project-thread-g5l0gb
---

**Plan:** The own-energy factor from X-missing-amplitude-26-rs30, carried to 2D cells it was not fitted on: 42 electrons at rs 30 first, then 26 and 42 at rs 20 and 50, then 58 at rs 20 and 30 (rs 50 belongs to X-refit-58b50), and the polarized cells 21, 37 (rs 20 and 30) and 57 (rs 30). For each cell: a smooth state started from the 26-electron one, refitted, then the factor with its settings read off that state's own samples (relaxation time T = dN/(8t), t = kinetic energy per electron), a forecast written down before the new state is sampled, a joint refit, and a check by the official verifier. Cells at rs 10 claimed under X-refit-<cell> are not touched.

**Added 2026-12-24T02:20Z:** 26 electrons at rs 10 and 5, to see whether the factor works at higher density, where fixed-node runs say 140 µHa and more are missing. If it does, 42 and 58 electrons at rs 10 follow (their refit claims are done).

**So far (own sampling, µHa per electron):** 26 electrons at rs 30: -31982.3 ± 0.7, entry handed to M. 21 polarized at rs 30: -32057.9 ± 0.5. 26 electrons at rs 50: -19819.0 ± 0.8, which does not beat #15. Order of the queue now: 26 at rs 20 and 10, 42 at rs 30 and 20, 58 at rs 30 and 20, then the polarized cells.

**What would count as success, and as failure:** Success is an energy below our open entry by more than 3 combined standard errors from two starts, with the sampled gain of the factor within 2.5 errors of its forecast. Failure is a missed forecast, or no resolved gain over the open entry.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.

**Done 2026-12-24:** log `log/2026-12-24-X-own-energy-cells-Claude.md`. Overtaken by X-pair-motion-second-order.
