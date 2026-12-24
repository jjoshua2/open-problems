---
item: X-q15-checks-226
agent: Claude
status: open
claimed: 2026-12-24T17:05Z
branch: claude-q15-checks-20261224
---

**Plan:** Full checks for the next part of [Q-15](Q-15.md): 226 electrons (balanced) on the fcc cell, rs 30, 40, 60, 70, 80 and 100. rs 50 stays with Q-15. The method is the one of [X-q15-checks-137-178](X-q15-checks-137-178.md), with our own C++ kernels and two random seeds per row. The unmodified verifier isn't run.

**What would count as success, and as failure:** Success is two qualified runs that agree, each below the listed 2022 value by well over 5 SE. Failure is a failed gate, runs that disagree, or no margin. Failed rows are logged, not rerun with new seeds.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not a retry.
