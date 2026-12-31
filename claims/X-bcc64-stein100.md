---
item: X-bcc64-stein100
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-31T22:39Z
branch: gas-reverse-and-recovery
index_commit: 8edbba4849a7197f253d72670e3677e431184923
system: HEG3D/bcc_64_P_64_0_100
method: Periodic Stein control variates for both independent direct estimates on archived positions. Strict gradients, analytic divergences, held-out whole chains and refitted jackknife
prior: E-436, X-bcc64-direct100, X-bcc64-parent100. Use the saved direct measurements only. Earlier kinetic and Hermiticity controls concern paired estimates
baseline: #457 49f5be37 vs joint 27afc17d at b306f836, seeds 1006441 and 1006442. Raw gap +0.06706 +/- 0.04113 microHa/e. Keep it unchanged
change: Add reciprocal shell and finite-range pair fields plus kinetic control, fixed standardized ridge 0.001, four folds by chain modulo 4 balanced by start. No reweighting or removal. Fit each state separately
gate: Pursue fresh replication only if the combined larger-of-blocking-or-refit-jackknife error falls by at least 10 percent, both time halves and starts agree within three errors, and gradient, periodicity, divergence and raw replay checks pass. Exploratory only, never revise the earlier decision
budget: One analysis of both full 64 by 2048 banks, no new chains. Max 4 CPU hours. Stop on missing coordinates, digest mismatch or parity failure. Distinct from Q-21 at rs 125
---

**2026-12-31 22:50 UTC.** Both original position archives verified by SHA-256. The strict native check passed and the parent replay finished. Recomputing the joint gradients, without drawing any new positions.

**Closed.** Single-draw variance improved but the error of the independent energy gap increased by 0.74%. Retain the raw comparison. [Log and evidence](../log/2026-12-31-X-bcc64-stein100-Codex.md).
