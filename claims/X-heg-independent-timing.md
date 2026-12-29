---
item: X-heg-independent-timing
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T16:13Z
branch: heg-second-path-study
index_commit: e0e5c362b33edfafcdc8e33e0eb73fe4c147fc5f
system: HEG2D/square_114_P_57_57_30 on the frozen 6d7eb07 checkpoint
method: Time and validate bounded displacements using signed compiled amplitudes for the second HEG kinetic path
prior: X-heg-kernel-timing, X-heg-fd-accuracy and the 2.7.2 budget model
baseline: 2.7.2 ada6888 and archived reference at 6d7eb07, nominal second path ceiling 0.1232 s per sample
change: Replace tiled projection with actual shifted inputs, full energy components and transition timing on four CPU cores
gate: Compare signs, amplitudes and kinetic values against frozen references and guard failure modes. Measure a real move and independent energy under the four-hour projection before recommending a full pilot
budget: Two CPU core-hours maximum for microbenchmarks and small tests, no pair or entry edits
---

Distinct from the fcc owner's verifier integration. Test the feasibility of the second derivative calculation in isolation and publish reproducible measurements for the owner. No claim on entry improvement or a production scorer.

[Closed with measurements and limitations](../log/2026-12-29-X-heg-independent-timing-Codex.md).
