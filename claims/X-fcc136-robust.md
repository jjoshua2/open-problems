---
item: X-fcc136-robust
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T03:03Z
branch: gas-order-robust
index_commit: 4d0d95bb6641521f8f61a8e92be2d60502be89c2
system: HEG3D/fcc_136_P_85_51_30
method: Robust fit of the 12 pair lifts from chain gradients using Hermiticity, positive regularized curvature and signed amplitude constraints. Compare same curvature with ordinary gradients
prior: E-437, X-fcc136-lift-recheck and X-fcc136-bounded. Raw bounded gain +0.043 +/- 0.174 microHa/e on 1536, heavy tails
baseline: PR 465 weights 6f1ba272 at -22654.98 +/- 0.63 microHa/e, strict double fd7178a1. Earlier constrained refit ed67ff1b
change: Spend old candidate rows only for estimating and holding out gradients. Use old 160-row pencil for fixed curvature. Four held-out chain folds and delete-one-chain direction stability. Keep all numerical and support limits
gate: Require compressed x64 and fit guards. Larger sampling only if held-out untrimmed quadratic forecast above 0.5 microHa/e, positive in 3 of 4 folds and all leave-one directions aligned. For a lead require fresh raw paired gain above 0.5 and 3 SE, control within 3 SE of #465 and no failing diagnostic. No ranking by unreliable errors
budget: One robust fit plus matched mean-gradient control. One new diagnostic parent bank of 16 chains by 32, seed 1363011, or 32 by 96 instead if forecast gate passes. Check both frozen trials on same rows if safe. No score or submission edits
---

**Closed 2026-12-30 UTC.** Training stability improved. Fresh gain +0.155 ± 0.216 µHa/e is unreliable and misses the threshold. No change to #465. [Log and evidence](../log/2026-12-30-X-fcc136-robust-Codex.md).
