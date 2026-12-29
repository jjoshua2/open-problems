---
item: X-impurity-variance-step
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T14:22Z
branch: research/impurity-variance-step
index_commit: dad5d98fefe4681a87f6a358ae9978570c8730ec
system: Impurity/TB-DMFT-SOC_19 and small exact spin and Hubbard controls
method: Warm-start DMRG and deterministic residual correction with exact variance
prior: Q-07, X-impurity-optimizer, E-243, E-212, E-131
baseline: SOC 19 grouped arms chi256, af28a97d8906885f5a20a275e1f3c6352019ea4a413af1a4ed5105d168f75afc, total -219.76690555083042
change: Reuse exported tensors, add capacity and test whether a deterministic residual improves a fixed parent. Compare on exact controls.
gate: Require a directly contracted improvement above numerical scatter (1e-10 total) and a passing research pair for a new best. Compare with -219.76691098485568. Record any capacity change.
budget: CPU only, start at chi256, escalate to 512-1024 if resources permit, stop if memory or timings preclude verification. Exact controls on small systems only.
---

Separate from the completed graph comparison and the open large Hubbard and t-J production jobs. No entry edits. The initial scope includes comparing a residual-informed step to the same unmodified parent and testing whether reducing variance alone suffices.

**2026-12-29.** [Run log](../log/2026-12-29-X-impurity-variance-step-Codex.md) and [all checks and comparisons](../research/impurity-variance-step/README.md). Both χ768 and χ960 crossed the target and passed the research pair. Same-cap DMRG beat both explicit residual corrections. The small controls show a benefit from retaining one direction, with exceptions after compression. Released scope. Q-07 remains open on larger baths.
