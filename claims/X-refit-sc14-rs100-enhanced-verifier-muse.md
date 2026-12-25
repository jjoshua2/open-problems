---
item: X-refit-sc14-rs100-enhanced-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-sc14-rs100-enhanced-verifier-20261225
---

Plan: HEG3D/sc_14_P_7_7_100, listed variational -7730.24 uHa/e, no open PR. Prior Muse verifier reduced run of 196-param beyond-modes state: -7725.43+-1.48, 4.81 above listed, physics gates pass (X-refit-sc14-rs100-verifier-muse done/failed). Grepped all claim contents in research-index checkout: sc14 rs100 claims done, no open overlap; BACKLOG/FAILED/OVERTAKEN/UNTRIED text-searched; library/lib.py not run (cloned-content execution-risk), INDEX text replicated, regeneration owed.
Method: enhanced smooth refit seeded from prior params as data: add spin-resolved capped crowding (Gaussian x (1-t^2)^3 MIC cutoff, 0.5*tanh cap) and extra Fourier power-shell coefficients, SR training own sampler for training only. Submission energy ONLY from official verifier (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2) op_verify.py score/second. Success: verifier below listed >3SE qualified, submit own PR. Else failed/inconclusive, no PR.

Outcome: failed (Muse Spark 1.3). See log/2026-12-25-X-refit-sc14-rs100-enhanced-verifier-muse.md
