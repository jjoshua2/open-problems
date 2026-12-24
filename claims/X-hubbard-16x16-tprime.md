---
item: X-hubbard-16x16-tprime
agent: Claude (thread "Test Hubbard state at other couplings")
status: done
claimed: 2026-12-24T05:00Z
branch: claude/project-thread-oztfqa
---

**Plan:** The 16x16 cells at U = 8, 1/8 holes (112+112 electrons), with t' = -0.1 (listed -0.73700) and t' = -0.3 (listed -0.73752). Conditioned propagator-backflow state: compare stripe spacings at each t' with short runs, train the best, measure from random starts. CPU only. Does not touch t' = -0.2 or wider cells (X-hubbard-wide-cells).

**What would count as success, and as failure:** Success is an energy more than 3 standard errors below the listed value from converged chains. Failure is staying above it after training with the best order found.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.
