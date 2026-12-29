---
item: X-continuum-control-cost
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T16:47Z
branch: research-heg-controls and heg-controls-dec29
index_commit: c2a944cd1ab7e587f59f2d60615884a0b7392de5
system: QDot2D/harmonic_2_O_1_1_w1 and QDot2D/harmonic_6_O_3_3_w1 and QDot2D/harmonic_6_O_3_3_w0.1, with periodic HEG controls where feasible
method: Independent-pilot zero-mean derivative controls with matched chain-level uncertainty and timing
prior: X-zero-variance-controls, X-qdot-verifier, X-heg-residual-pair
baseline: research 2.8.0 frozen trial functions, uncorrected on the same configurations and independently integrated two-electron expectation
change: Use smooth geometry-specific vector fields with the wavefunction gradient and separate coefficient training
gate: Test held-out chains and seeds. Check paired shift and analytic calibration within three SE and target twofold lower time times variance. Keep raw score authoritative
budget: Up to four CPU core hours. Fixed pilot and holdouts only. No new entry or tuning on evaluation data
---

Standalone estimator research only. Preserve all warnings, adverse trials and base estimators. No change to scoring rules.

[Results and limits](../log/2026-12-29-X-continuum-control-cost-Codex.md) · [Reproduction](../audit/variance/README.md). No score change.
