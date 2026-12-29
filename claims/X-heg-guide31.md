---
item: X-heg-guide31
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-26T03:27Z
branch: codex/heg-guide31
index_commit: 8504f51e86ae986aaf26491b2700d5ab40f903ff
system: 2D HEG polarized triangular cell N128 rs31 final twists 10 and 11
method: Gradient guide and crossed scalar fits at 128/31
prior: X-heg-cap-grid
baseline: D pair at 8802d3624878922c76f9a2683d6a86c9e8aa87ed, −.306 ± .083 µHa/e fluid minus crystal
change: Concentrate sampling near kinetic tails, then test crossed fits
gate: Independent chains, three chain and block errors for a resolved preference
budget: Three completed guided repeats, 1179648 retained. 12 CPU core hours
---

**Plan**

Continue Q-06 and X-heg-cap-grid. At 128/31 compare the frozen D polarized fluid with a fully independent translation-projected crystal, fresh kinetic guidance on the fluid and bounded translation sampling for the crystal. Test further regularization or transfer of the density amplitudes on held-out samples. Research only.

**Decision**

Quote both final twists and use equal weights. Require sign agreement in independent batches, kinetic and mixing checks, and a fresh contrast over three chain and block errors for a resolved preference. Treat a measured small margin as inconclusive and missing usable data as unresolved. Record a significant loss as failed. Score smooth changes by paired gains, confirm independently and keep their precision separate from absolute errors.

**Prior work**

The earlier guide reused a pooled crystal and gave +.074 ± .221 at 128/31 while ordinary sampling gave −.306 ± .083. V-009 used other fields. F-012 was an order diagnostic. This tests the close energy difference with a new crystal and disjoint measurements.

[Completed study](../log/2026-12-26-X-heg-guide31-Codex.md) on 2026-12-26.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown. [Log](../log/2026-12-26-X-heg-guide31-Codex.md).
