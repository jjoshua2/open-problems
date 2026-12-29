---
item: X-heg-cached-replay
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T16:47Z
branch: research-heg-controls and heg-controls-dec29
index_commit: c2a944cd1ab7e587f59f2d60615884a0b7392de5
system: HEG3D/fcc_184_P_161_23_80 on the 37437346 archived state
method: Matched proposal replay and signed incremental displacements for independent second energies
prior: X-heg-fcc-kernel-timing, X-heg-independent-timing, X-heg-fast-kernel-option
baseline: research-stable 2.8.0 and frozen fcc full rebuilds using the same inputs, seeds, gradients and Ewald sums
change: Reuse the center for independent one-electron displacements. Compare every accept and reject with rebuilds and keep component errors
gate: Zero decision and sign discrepancies, retain existing kinetic checks. Report medians at equal work, no promotion from a microbenchmark
budget: CPU only, up to three core hours, no entry or production pair
---

Does not own the kernel integration. Isolated test and reusable diagnostics for Claude's backend work. No Q-15 optimization.

[Results and limits](../log/2026-12-29-X-heg-cached-replay-Codex.md) · [Reproduction](../audit/incremental/README.md). No score change.
