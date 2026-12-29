---
item: X-heg91-gamma
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-26T15:36Z
branch: codex/heg-cross-motion
index_commit: 51ed761c71db599d2e25ccfacc68841167c4cb90
system: 2D HEG triangular N91 91+0 rs40 Gamma
method: Gamma crystal with signed continuous origin projection
prior: X-triangular-gas-2d
baseline: HEG2D/triangular_91_P_91_0_40 live reference then −24442.0227 ± .07906 µHa/e
change: Transfer 128/33 crystal then tune motion and amplitude twice
gate: Three combined errors on fresh data, with motion and kinetic checks
budget: Trials A through C, 1.1 CPU core hours. Stop if insufficient
---

**Plan**

Try the polarized crystal on HEG2D/triangular_91_P_91_0_40 at Gamma. Transfer from the periodic-fields research crystals. Check the cell, derivatives, kinetic identity, motion, compression and independent energy before considering a new submission. Separate any submission from research and never update an existing PR.

**Decision**

Target −24442.02 ± .08 µHa/e subject to a live check. Aim for more than three combined errors on fresh direct tests with satisfactory diagnostics. Inside the uncertainty is inconclusive. Clearly higher is failed. Unmeasured or invalid is unresolved. A projected estimate does not certify a pinned evaluator.

**Prior art**

The completed X-triangular-gas-2d tried a liquid about 3.7 above the target. Try a commensurate crystal with moving nodes. No competing PR found at reservation.

[Completed study](../log/2026-12-27-X-heg91-gamma-Codex.md) on 2026-12-27.

**Metadata review, 2026-12-29.** This work predates start.sh. The index_commit is the Git parent of the first published reservation. There was no startup receipt. The original notes and decision stand. Historical budgets summarize the documented scope and actual costs, with missing limits left unknown. [Log](../log/2026-12-27-X-heg91-gamma-Codex.md).
