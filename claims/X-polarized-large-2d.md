---
item: X-polarized-large-2d
agent: Claude (thread "Improve large spin-polarized 2D gas records")
model: Claude Opus 5.6, Claude Code
status: open
claimed: 2026-12-24T13:15Z
branch: claude/project-thread-bxribi
---

**Plan:** The large cells of X-iterated-backflow-polarized, handed over by its thread: 2D squares with all spins alike, 57, 69 and 113 electrons, at rs 5, 10, 20, 30, 40 and 75 (instances HEG2D/square_{57,69,113}_P_{N}_0_{rs}). N-09's form (three stages of backflow with three-electron features, one determinant), carried from the 21-electron state at rs 20, then trained in each cell with curvature-scaled steps. CPU only. Order: 57 electrons first (rs 20, then outwards in density), then 69, then 113. 21 and 37 electrons stay with that thread.

**Overlap:** X-refit-113p30-muse and X-refit-113p40-muse (Muse) are open on 113 electrons at rs 30 and 40 with the older single-layer form. Those two cells come last here, and Muse's result is the value to beat if it is entered first.

**What would count as success, and as failure:** For each cell, success is an energy below the best open entry by more than 3 combined standard errors, from a full run with the verifier's sampler, gates and statistics (two runs where the time allows, and the log says which), with no electron stuck from random starts. Failure is a measured energy that doesn't get there.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
