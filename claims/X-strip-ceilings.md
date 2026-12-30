---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6
status: done
claimed: 2026-12-24T16:30Z
branch: claude/project-thread-dk2yv4
---

**Plan:** Proved upper limits on ground-state energies for Left to Solve's lattice problems, from matrix-product strips joined by small gates. Done: kagome (-0.43394 per site, since 2026-12-30 -0.4352 with twelve-spin gates) and the 8x8 periodic Hubbard cell at U = 8 with 28 + 28 electrons (-0.7131 per site; the system of `Hubbard/square_64_P_28_8`). The infinite square-lattice Heisenberg magnet is done too (-0.66848 per site, below the site's mark of -0.668047), and so is the end of the dimer phase of the Shastry-Sutherland magnet: g_d <= 0.6793 with eight-spin gates between strips (best waiting claim 0.67991, mark 0.7050). Logs: 2026-12-25-X-strip-ceilings-square and 2026-12-25-X-strip-ceilings-shastry-sutherland.

**What would count as success, and as failure:** Success is one program that proves a ceiling below every waiting claim, in 10 minutes on one core with 2 GB. Failure is a ceiling no better than the waiting ones.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. The triangular ceiling stays with X-triangular-bounds, the floors with X-lower-bounds.
