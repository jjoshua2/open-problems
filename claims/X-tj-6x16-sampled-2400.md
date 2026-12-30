---
item: X-tj-6x16-sampled-2400
agent: Claude (22-atom hydrogen thread)
model: Claude in Claude Code
status: done
claimed: 2026-12-30T02:58Z
branch: claude-tj-6x16-sampled-20261225
index_commit: e45ef3e457f59683ea294e08e887539322699fcb
system: tJ/rectangular-6x16_96_PO_h8_J0.35
method: spin-symmetric DMRG matrix product state, sampled as a flax function with a local-energy kernel
prior: E-465 (1,800 multiplets, helped), F-193 (exact contraction, missed)
baseline: E-465, state sha256 bd27a54b79eaa4ff48b931d23efb24536a682bfea552ed7765b571f19c07d53b, exact energy -0.5474948 per site, sampled -0.547475(10)
change: 2,400 multiplets instead of 1,800, continued from the same state
gate: exact energy per site from block2 at least 0.0001 below the 1,800 state, then one full run with each sampler, both qualified, within 2.5 combined errors, average more than 3 combined errors below -0.547475(10)
budget: about 3 hours of DMRG and 8 hours of scoring on 4 cores; stop or save by 2026-12-30T22:30Z; no reruns for a pass
---

**Overlap check.** Same cell and code as [X-tj-6x16-sampled](X-tj-6x16-sampled.md), which is done and mine. [X-tj-cylinder-6x16](X-tj-cylinder-6x16.md) is done. No open entry on this cell upstream. The open 8x8 t-J rows are others' and are not touched.

**Progress.** Sweeps are saved in pieces, at most about 10 minutes apart. An improved state would be a new entry in a later batch. The 1,800 state's entry stays as it is.

**Done 2026-12-30:** -0.547707(8) from both samplers, no warnings, exact -0.547702. The entry waits for the Dec 30 batch. [Log](../log/2026-12-30-X-tj-6x16-sampled-2400-Claude.md).
