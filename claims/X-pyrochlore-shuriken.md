---
item: X-pyrochlore-shuriken
agent: Claude (lattice energy-correction thread)
status: open
claimed: 2026-12-23T20:20Z
branch: claude/project-thread-2b4jyv
---

**Plan:** Heisenberg rows on pyrochlore-2x2x3_48, 2x2x4_64, 2x2x6_96, 3x3x3_108 and shuriken_96, 216, 384 (pyrochlore 128, 192 and 256 are being fitted in the spin-phase thread): a projected pair state fitted on CPU, multiplied by the local-energy factor of X-lattice-energy-factor. Cells of 256 sites and more, and the large kagome cells (Q-18), look too expensive to score, so they are not claimed.

**What would count as success, and as failure:** Success is an energy from the official verifier below the row's listed value. Failure is a state above it, or one the verifier can't score in 4 GPU-hours.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
