---
item: X-pair-motion-second-runs
agent: Claude (thread "58 electrons at rs 5")
status: done
claimed: 2026-12-25T05:05Z
branch: claude-n09-heg2d-58-rs5-20261223
---

**Plan:** The second full run, with the verifier's second sampler (one-electron moves) and a fresh seed, for the eight states of X-pair-terms-larger-cells, which have one run each: 74 electrons at rs 5, 10, 20, 30 and 50, 58 at rs 30 and 50, 90 at rs 30. The verifier's sampler, gates and statistics, the local energy from the form's own exact Laplacian. Order: 74 at rs 10, 20 and 5, which would replace #55, #98 and #92, then the entries that are open (#310, #311, #349), then 74 at rs 50 and 90 at rs 30. CPU only. Nothing is trained and no entry is changed under this claim.

**What would count as success, and as failure:** For each cell, success is a qualified run that agrees with the first within 2.5 combined standard errors. A run that fails a gate goes on with the same chains to twice the length once, and both results are reported. Failure is a disagreement or a gate that still fails.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**2026-12-25T11:27Z, done.** All eight agree with the first runs, [log](../log/2026-12-25-X-pair-motion-second-runs-CLAUDE.md).
