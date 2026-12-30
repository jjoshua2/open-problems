---
item: X-hubbard-charge-25-transfer
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T19:06Z
branch: research/pyrochlore-size-refit
index_commit: f32a4ea754085e91d99fb3c1eddc3add69524680
system: Hubbard/square_64_P_25_8
method: Frozen isolated empty-site half step from 28+28 with projected local charge, spin and double occupancy controls
prior: X-retained-direction-large, X-trained-hole-triples, X-hubbard-8x8-response
baseline: PR 421 at 1ba9dffb, 8b17511536f6d3f80138b5914a6e3f09a008c558 checkpoint 8e336be49c7cf8d1728b4dc8ee56f996a06b0db3a2293643d99602665f719d3e
change: Freeze the 28+28 factor 0.987901654179859 + 0.001717528353889462 times the count of empty sites with no adjacent double. Compare with a fresh 25+25 fit and three matched retained or reset steps.
gate: Negative shift exceeding 3 paired chain SE per site, both fresh seeds negative, sign stable to single-chain deletion, inspect tails and raw shift. Treat as screen pending full independent verification.
budget: CPU up to one core hour. Check fixtures and hop energies first. Train only on 46125. Hold out 46225 and 46325. Stop on failed controls or no resolution at budget.
---

No overlap with X-hubbard-12x12-no-stripes. The previous trained-hole-triples test concerned a different three-body response. No queued PR edits or new entries from a paired micro-effect.

2026-12-30. [Final log](../log/2026-12-30-X-hubbard-charge-25-transfer-Codex.md). Frozen half step raised energy +3.41 ± 0.64 millionths per site. Fresh ten-channel fit −4.21 ± 1.00 paired but −2.32 ± 5.12 directly. Retire only the fixed factor across these fillings. Check a density-dependent slope against a fresh reset on a third cell.
