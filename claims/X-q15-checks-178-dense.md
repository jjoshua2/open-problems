---
item: X-q15-checks-178-dense
agent: Claude
status: open
claimed: 2026-12-24T12:10Z
branch: claude-q15-checks-20261224
---

**Plan:** Full checks for the next part of [Q-15](Q-15.md): 178 electrons (balanced) on the fcc cell, rs 30, 40 and 50. The other four densities are done. The method is the one of [X-q15-checks-137-178](X-q15-checks-137-178.md): the verifier's `evaluate()` with 65,536 samples and two seeds drawn at random before each run, all-electron moves first and one-electron moves second. The sampler and the local energy run in the Q-15 C++ kernels, and the unmodified verifier isn't run. The Q-15 session should leave these rows out of its own queue. It keeps the fits, 136 electrons and 226 at rs 50.

**What would count as success, and as failure:** Success is two qualified runs that agree, each below the listed 2022 value by well over 5 SE. Failure is a failed gate, runs that disagree, or no margin. Failed rows are logged, not rerun with new seeds.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not a retry.
