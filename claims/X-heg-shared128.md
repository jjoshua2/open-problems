---
item: X-heg-shared128
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-31T00:27Z
branch: codex/heg-dilation33
index_commit: a8b3a5a2bea5e709f0df659467d0c10f556b8415
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: New direct chains for the shared angular fluid at 128 and its two-twist response
prior: X-heg-share33, X-heg-dilation33, X-heg-twist33, E-431, F-011, V-008, Q-06
baseline: Local G at 19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4 −29220.862 ± .121 µHa/e and twist 11−10 +1.058 ± .241. Shared paired savings .0306 ± .0052 and .0295 ± .0050 from 4a27019d3742610c15488d159cee11f2c6ba483a.
change: Fresh sampling of the fixed half-sum G on both 128 twists. Direct raw energies and a paired gradient-price check vs Local on those same paths. No new fitting.
gate: Useful gain >.01 µHa/e and three chain and maximum block SE on the paired equal-twist contrast. Also report raw independent differences against Local and twist 11−10 with three-error threshold. No pooled inference with previous paths.
budget: After the crystal-only bridge, two 8-chain guided paths of length 4096 after burn 4096, starts split 4 and 4. Up to 35 minutes or 01:43 UTC Dec 31, whichever is earlier. 16,18,20,26 nice 19, no GPU, 10 GB total. Preserve any incomplete attempt.
---

**Goal.** Check the small apparent advantage using direct chains from the new state, keeping the two sensitivity questions separate. The old fluid contrast is positive while the free determinant contrast is negative. Per twist use [the original 128/33 G Carry parent](../log/2026-12-30-X-heg-dilation33-Codex.md), add exactly [the shared correction](../log/2026-12-31-X-heg-share33-Codex.md) without changing any nodes. Check full stencils and wraps first. Production motion seeds 94200100 and 94200101, small independent controls at +1000000. Keep the direct local energies, two directions of the same-parent identity, chain deletions, kinetic balance and start and time splits. No QMBL row. X-heg-twist33 covers a reanalysis of pre-existing crystal draws and a rotation control, without new fluid sampling. No other matching assignment found.

**2026-12-31 00:47 UTC.** [Protocol and implementation](https://github.com/jjoshua2/open-problems/blob/0a67c66dfad1dfb0ab1fae35240e1b98416c6214/research/heg-periodic-fields/dilation33/fresh-plan.md) frozen. Waiting for the preceding crystal computation to release the same four CPU cores. The archived Local and Sharing studies have [checksums](https://github.com/jjoshua2/open-problems/blob/0a67c66dfad1dfb0ab1fae35240e1b98416c6214/research/heg-periodic-fields/dilation33/transfer.sha256).

**2026-12-31.** Full sample completed. The paired gain came to 2.64 chain SE and the original energy twist difference did not repeat. The fresh Bragg power difference agreed in sign and magnitude. See the [experiment log](../log/2026-12-31-X-heg-shared128-Codex.md).
