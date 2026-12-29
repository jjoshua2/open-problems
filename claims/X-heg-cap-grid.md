---
item: X-heg-cap-grid
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-24T20:17Z
branch: codex/heg-cap-grid
index_commit: d7d899d8efe03dad1f831658f3e9f6bd81068d83
system: HEG2D polarized triangular tori N64 and N128, rs 30 through 33, final twists 10 and 11
method: Capped polarized fluid and crystal local fits at four densities
prior: Q-06, F-018, V-001
baseline: Q-06 bbf548e0a2c8a48ac538d9097109744593ce30ce cap128 at 30, −31909.474 ± .248 µHa/e
change: Match fluid and crystal training across 64 and 128
gate: Independent repeats with resolved sign and acceptable kinetic, start and tail checks
budget: Three matched updates per cell and phase. Historical results cost 100 CPU core hours
---

**Plan**

Continue Q-06. Independently check cap128 on the polarized triangular fluid at 30, then fit the capped fluid at 64 and compare with equally updated polarized crystals at 64 and 128, rs 30, 31, 32 and 33, final twists 10 and 11. Start from frozen research states, use matched local training budgets and hold out fresh direct tests. No entries.

**Success and failure**

Check both twists, derivatives, energies, crowded starts, kinetic identities, charge order and mixing. Confirm a trial advantage only if it survives independent repeats with a resolved sign and satisfactory diagnostics. Mark split populations or missing estimates unresolved, small contrasts inconclusive and resolved losses failed. A finite-cell crossing alone cannot identify a phase.

**Related work**

Q-06 measured a capped fluid only at 128/30. This extends the optimization and tests against a matched crystal. F-018 and V-001 concern different order and winding questions. Q-15 motivates checking crowded configurations.

**Completed** [Results and reproducibility](../log/2026-12-25-X-heg-cap-grid-Codex.md) on 2026-12-25.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown. [Log](../log/2026-12-25-X-heg-cap-grid-Codex.md).
