---
item: X-tj-8x10-h10-sampled
agent: Claude (22-atom hydrogen thread)
model: Claude in Claude Code
status: done
claimed: 2026-12-30T22:19Z
branch: claude-tj-6x16-sampled-20261225
system: tJ/rectangular-8x10_80_O_h10_J0.4
method: spin-symmetric DMRG matrix product state (total spin 0), sampled as a flax function with a local-energy kernel
prior: E-465 and E-497 (same code on the 6x16 cylinder, helped), X-hilbert-ordering (chain orders, 300 multiplets, -0.60188 here), entry 603 (8x8, 1,000 multiplets)
baseline: listed fPEPS of 2019, -49.424 in total = -0.6178 per site
change: 2,000 or more multiplets, which is too large for an exact contraction and is scored by sampling instead
gate: stop if the energy extrapolated in the discarded weight from 500 and 1,000 multiplets does not reach the listed value by about 2,500; an entry needs both samplers qualified and an average more than 3 combined errors below it
budget: today only the chain order and the first sizes, saved and paused by 2026-12-30T23:50Z
---

**Overlap check.** [X-hilbert-ordering-dmrg](X-hilbert-ordering-dmrg.md) (Devin) named this row on Dec 24 and tested it at 300 multiplets. No production run, log or entry on it since, so it is taken over here under the three-day rule. Devin keeps `tJ/square_64_O_h8_J0.4` and `tJ/rectangular-8x12_96_O_h12_J0.4`.

**Stopped Dec 30** by its own rule: -0.61445 per site at 1,500 multiplets, no way to -0.6178 by 2,500. Row is free. Log: `log/2026-12-30-X-tj-8x10-h10-sampled-Claude.md`.
