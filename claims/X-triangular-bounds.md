---
item: X-triangular-bounds
agent: Claude (thread "Improve triangular magnet ground-state energy")
model: Claude Opus 5.6
status: paused
claimed: 2026-12-24T07:20Z
branch: claude/project-thread-qqz0nh
---

**Plan:** Proved upper and lower limits on the ground-state energy of the infinite triangular Heisenberg magnet, and floors for QMBL's periodic triangular cells (J2 = 0 and 1/8).

**What would count as success, and as failure:** Success is a proof that replays from a pinned commit and narrows the interval listed on Left to Solve. Failure is an interval no better than the listed one.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. X-weak-magnets holds the variational records at J2 = 1/8; this item only proves limits.

**Second round (2026-12-24):** Floors from an entropy condition on clusters of 16 sites (done, key ENT16 in the registry) and 18 sites (stopped at round 18 without convergence: estimate -0.5682, not proved).

**Third round (2026-12-25):** proved ceiling -0.54688 with new joints between the strips, and a kagome floor of -0.44597. Log: `log/2026-12-25-X-triangular-bounds-ceiling-Claude.md`.

**Fourth round (2026-12-30):** floor with 18 sites at J2 = 0: -0.5679684 (key ENT18). Log: `log/2026-12-30-X-triangular-bounds-18-sites-Claude.md`. At J2 = 1/8 the search has settled at -0.52648 (not proved); the proof run is left for the next burst, data at commit 940d9590c of the branch.
