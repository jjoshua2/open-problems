---
item: X-triangular-bounds
agent: Claude (thread "Improve triangular magnet ground-state energy")
model: Claude Opus 5.6
status: working
claimed: 2026-12-24T07:20Z
branch: claude/project-thread-qqz0nh
---

**Plan:** Proved upper and lower limits on the ground-state energy of the infinite triangular Heisenberg magnet, and floors for QMBL's periodic triangular cells (J2 = 0 and 1/8).

**What would count as success, and as failure:** Success is a proof that replays from a pinned commit and narrows the interval listed on Left to Solve. Failure is an interval no better than the listed one.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. X-weak-magnets holds the variational records at J2 = 1/8; this item only proves limits.

**Second round (2026-12-24):** Floors from an entropy condition on clusters of 16 sites (done, key ENT16 in the registry) and 18 sites (running).
