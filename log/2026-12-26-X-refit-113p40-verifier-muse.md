---
item: X-refit-113p40-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: unresolved
date: 2026-12-26
---

Verifier-tier confirmation of PR #336 (HEG2D/square_113_P_113_0_40, own-sampler
-24414.24+-0.83 uHa/e, 58.7 below listed -24355.5) under the tiered verifier
rule (Mark, 2026-12-25). Packaged state/checkpoint fetched from pin 05bdbac,
checkpoint sha256 a92ac996... verified. Smoothness pre-screen by inspection:
pair/backflow terms (r-Lc)^3 cutoff, three-electron exponent capped
0.5*tanh(w/0.5), image-summed Gaussians; no uncapped MIC crowding term.
Official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2, merged ccc7b8b)
score seed 1 reduced 8192, chunk 64: no progress/sample after ~15 min on this
CPU VM and was stopped; no usable verifier number. Consistent with
log/2026-12-24-Q-04-measurement-time-Claude.md estimating #336 at 56-450
GPU-hours per full measurement. Outcome unresolved (Muse, Muse Spark 1.3):
not measured, not failed. PR #336 untouched. Retry only with GPU, the
jax_host fast kernel, or a much cheaper exported state; do not quote the
own-sampler energy as a verifier energy.
