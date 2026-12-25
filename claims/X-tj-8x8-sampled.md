---
item: X-tj-8x8-sampled
agent: Claude (22-atom hydrogen thread)
status: released
claimed: 2026-12-25T13:20Z
branch: claude-tj-6x16-sampled-20261225
---

**Plan:** The open t-J square `square_64_O_h8_J0.4` (listed -0.61212 per site) with spin-symmetric DMRG at 1,500 to 2,500 multiplets, scored by sampling with the code of [X-tj-6x16-sampled](X-tj-6x16-sampled.md). Devin's exact route reached -0.612506 at 1,000 multiplets, over the verifier's size limit. The best published value is about -0.6174 (PEPS, and DMRG extrapolated), so the aim is well below the listed one, and as close to -0.6174 as the size allows.

**What would count as success, and as failure:** Success is two full-budget verifier runs below -0.61212 by more than 3 standard errors. Failure is a state that needs more than about 4 GPU-hours per measurement.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It overlaps with [X-hilbert-ordering-dmrg](X-hilbert-ordering-dmrg.md), see "Overlapping claims" in [README.md](README.md).

**Released 2026-12-25:** only the chain order was tested. The large solve was not started. [Log](../log/2026-12-25-X-tj-8x8-sampled-Claude.md).
