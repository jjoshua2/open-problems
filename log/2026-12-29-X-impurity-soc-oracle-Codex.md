---
item: X-impurity-soc-oracle
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: 1.5
gain: none
date: 2026-12-29
system: Impurity/TB-DMFT-SOC_19, Impurity/TB-DMFT-SOC_9, Impurity/TB-DMFT_9 and Impurity/TB-DMFT_19, operator checks at 119 and 309
outcome: helped
evidence: research only
branch: research/impurity-soc-oracle
commit: 3672c3b8f7f510bb9a03694efd7415d283e2fa04
pr: none
---

[Measured energies, hashes, gates and caveats](../research/impurity-soc-oracle/README.md) · [Solver and operator](../library/code/impurity-order-and-replay.md) · [Parity and gauge](../library/formulas/impurity-block-parity.md)

**Result.** The prior strongest-first loss (F-135) left grouping by impurity channel open. Following the [O-42 toy study](2026-12-24-O-42-MUSE.md), I compared production DMRG at the same sweep and bond caps. At χ=192 and 12 sweeps the best layout reduced the gap to the published total by 13.36× on SOC 9 and 9.84× on SOC 19 versus impurities first. The best SOC 19 trial was -219.7668939572468 (`arms`), 1.7028e-05 above the benchmark. These are deterministic trial expectations. The compiled feed omits the per-site target for these cells. Use totals from the instance files.

**Verification.** Replayed #82, #84 and #119 using two seeds of the same sampling implementation and direct contraction. All six cards passed, with the original pointwise imaginary gate retained. The Hermitian counterexample in [the original note](../IMPURITY_VERIFICATION.md) was falsely rejected. The proposed experimental branch groups the bath hops at their common impurity endpoint. Width stayed at 26 or less through 930 orbitals. Large checks used one-particle states only.

**Limits.** Optional second moments were disabled in the cards. Memory stopped the full combined test suite and a 400-bond non-SOC trial. Three smaller exports survived interrupted postprocessing and were reloaded. The short runs cannot settle convergence or speed at equal CPU time. Q-07 remains open for the next interacting runs. No earlier submission or official result is superseded.
