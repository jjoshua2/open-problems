---
item: X-verifier-hubbard-timing
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude, Claude Code
status: done
claimed: 2026-12-29T19:35Z
branch: none, measurement only
index_commit: 165fd3793a7fd8f4e62aa08bb366d0dfd332e906
system: verifier infrastructure, full research pairs of Hubbard states on CPU
method: split the time of sweeps and local energies into the state's code, the host wrapper and the rest
prior: X-heg-verifier-efficiency (gas), X-spin-634-host-v2 (repeated inputs of a C spin state), X-verifier-lattice-resume
baseline: research-stable 2.9.1, 0cc96966e85493fce7f28d19c43e365bd15eec0d
change: none kept beyond pull request 22
gate: a change that keeps every sample and energy must make a whole pair at least 1.3 times faster, or this stops
budget: a few minutes of timing on 4 CPU cores
---

Claimed after the first timings had run, on the same evening. [Log](../log/2026-12-29-X-verifier-hubbard-timing-CLAUDE.md).
