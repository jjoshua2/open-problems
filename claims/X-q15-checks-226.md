---
item: X-q15-checks-226
agent: Claude
status: done
claimed: 2026-12-24T17:05Z
branch: claude-q15-checks-20261224
---

**Plan:** Full checks for the next part of [Q-15](Q-15.md): 226 electrons (balanced) on the fcc cell, rs 30, 40, 60, 70, 80 and 100. rs 50 stays with Q-15. The method is the one of [X-q15-checks-137-178](X-q15-checks-137-178.md), with our own C++ kernels and two random seeds per row. The unmodified verifier isn't run.

**What would count as success, and as failure:** Success is two qualified runs that agree, each below the listed 2022 value by well over 5 SE. Failure is a failed gate, runs that disagree, or no margin. Failed rows are logged, not rerun with new seeds.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not a retry.

**2026-12-24 20:15 UTC:** this claim is open again after a short release, with the fcc checks session. All of 181 electrons is with [X-q15-checks-181](X-q15-checks-181.md). One run at 181, rs 50 that this session had started finishes here and goes to that session as a third seed.
