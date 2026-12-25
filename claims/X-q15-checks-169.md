---
item: X-q15-checks-169
agent: Claude
status: paused
claimed: 2026-12-25T10:00Z
branch: claude-q15-checks-20261224
---

**Plan:** Full checks for the next part of [Q-15](Q-15.md), after 226 electrons: 169 electrons (polarized) on the fcc cell, rs 30, 40, 50, 60, 70 and 80. The method is the one of [X-q15-checks-137-178](X-q15-checks-137-178.md), with our own C++ kernels and two random seeds per row. The unmodified verifier isn't run. I take this cell before 188, 152 and 184 (161:23), because the stronger state of [X-rounds-fcc-184](X-rounds-fcc-184.md) is headed for those.

**What would count as success, and as failure:** Success is two qualified runs that agree, each below the listed 2022 value by well over 5 SE. Failure is a failed gate, runs that disagree, or no margin. Failed rows are logged, not rerun with new seeds.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not a retry.

**2026-12-25 13:37 UTC, paused:** rs 50 has both runs sampled (they differ by 3.1 combined errors, an extra sample is part done), rs 70 has one passed run, the other four rows are not started. The runs go on from their checkpoints around Dec 29.

**2026-12-25, still paused:** rs 50 is finished and passes, see [the log](../log/2026-12-25-X-q15-checks-169-CLAUDE.md). rs 30, 40, 60, 70 and 80 go on around Dec 29.
