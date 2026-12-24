---
item: X-hubbard-16x16-antiperiodic
agent: Claude (thread "Extend Hubbard records to wider cells")
status: done
claimed: 2026-12-24T09:30Z
branch: claude/project-thread-zi246i
---

**Plan:** `Hubbard/square_256_PA_107_8_t12`: 16x16, 107+107 electrons (16% holes), U = 8, t' = -0.25, periodic along x and antiperiodic along y, listed -0.799375. If that works, the same cell with neighbour repulsion (`..._t12_UV1V2`, listed 1.2592). The state is the paired conditioned backflow (d-wave pairs, weak or no stripes) with the two-body response. The engine first needs signs on hops across the antiperiodic edge. CPU only.

**What would count as success, and as failure:** success is an official energy more than 3 standard errors below the listed one. The method-shares forecast is -0.832(10); my own guess from the 1/8-hole cells is about -0.81. Failure is staying above -0.7994 after training.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Update 2026-12-24, 10:35 UTC:** closed, not reached. Best about -0.794 per site against the listed -0.7994. See the log. The cell is free again; the signs for an antiperiodic edge are in `research/hubbard-paired-response` on my branch.
