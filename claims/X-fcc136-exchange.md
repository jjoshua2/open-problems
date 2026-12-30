---
item: X-fcc136-exchange
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T18:00Z
branch: gas-parent-exchange
index_commit: 86d3de2c2b7e3f8a292c2d506020b1f3bf078a4f
system: HEG3D/fcc_136_P_85_51_30
method: Mix the signed trial-to-parent ratio with symmetric opposite-spin exchanges of electron positions on the frozen #465 sampling density. Log-only matched pilot
prior: E-437, X-fcc136-mixedburn, X-fcc136-mixedcheck. Mixed launch prevented stalls but ratio R-hat 1.178 after 64 cycles. Does not overlap the 274 checks
baseline: #465 parent 6f1ba272 and frozen 8a38b332 from 1e77ae97. Strict fd7178a1. Same launch, same total proposals and held fixed scales
change: Replace eight of ten plain moves with uniform opposite-spin swaps after ten drift moves. Metropolis correction from the full signed state's log magnitude. Compare unchanged 10 drift + 10 plain on the same starts. No tuning, score or energy selection
gate: Primary signed-ratio bulk ESS per full cycle including mutation cost and ESS per elapsed second. Useful if bulk ESS per second improves at least 1.5x, split ratio R-hat improves, no low starts, sign or nonfinite failure, log magnitude and ratio means agree within 3 paired start SE. Call resolved only below 1.01 with both halves and per-chain extremes checked. Joint chain deletions and tail ESS secondary
budget: Seed 1363061, 24 new mixed starts shared between two arms, then 160 cycles per arm after the launch observation, 7680 ratio measurements. Independent random streams. Validate against strict and packaged checks, log costs, no training or entry edits
---

**Closed 2026-12-30 UTC.** Spin swaps helped ratio throughput, but R-hat 1.036 still misses 1.01. The matched trajectory experiment is separate. [Log and evidence](../log/2026-12-30-X-fcc136-exchange-Codex.md).
