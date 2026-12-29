---
item: X-heg-trained-controls
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T17:20Z
branch: research-heg-transfer and heg-transfer-review
index_commit: 44763c379f8b2d27dff5fba1f0822e3feb054c1b
system: HEG2D/square_114_P_57_57_30 and HEG3D/fcc_184_P_161_23_80
method: Fixed compact periodic derivative fields with independent pilot and held-out chains on trained states
prior: X-continuum-control-cost and X-zero-variance-controls
baseline: Unadjusted compiled local energies on the same held-out configurations of both frozen checkpoints
change: Trained backflow and three-body factors instead of a free determinant. Use nonsingular 2D fields
gate: Aim for twofold reduction of time times variance including pilot, raw and paired shifts within three SE against controls, inspect mixing. No score adjustments
budget: CPU only, small calibration and two fixed holdouts per state, up to four core hours. No training or ranking
---

Separate diagnostic requested by the owner. Claude owns integration. Keep production scoring unchanged.

[Results and limits](../log/2026-12-29-X-heg-trained-controls-Codex.md) · [Reproduction](../audit/trained-gas/README.md). No score change.
