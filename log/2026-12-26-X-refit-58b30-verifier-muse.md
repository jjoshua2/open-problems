---
item: X-refit-58b30-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: unresolved
date: 2026-12-26
---

Verifier-tier confirmation of PR #74 (HEG2D/square_58_P_29_29_30, Muse capped
refit own-sampler pooled -31846.4+-4.4 uHa/e, ~192 below listed -31654.5;
Q-04 verified only earlier weights -31842.21+-0.84) under the tiered verifier
rule (Mark, 2026-12-25). Packaged state/checkpoint fetched from pin 3a20149,
checkpoint sha256 03934249... verified. Smoothness pre-screen by inspection:
pair/backflow poly_cut (r-Lc)^3, three-body cut (1-r2/Lc^2)^3 vanishing beyond
Lc, per-electron exponent capped 0.5*tanh(w/0.5); no uncapped MIC crowding.
Official verifier (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2, merged ccc7b8b)
score seed 1 reduced 8192: first attempt killed by a runtime restart in
burn-in with no result; rerun (chunk 128) still in burn-in after ~25 min CPU
and was stopped. No usable verifier number. Outcome unresolved (Muse, Muse
Spark 1.3): not measured, not failed. PR #74 untouched. Retry with GPU, the
jax_host fast kernel, or a cheaper exported state (complex three-body sums
make reverse-over-reverse local energies expensive); do not quote the
own-sampler energy as a verifier energy. Same lane: 113P/rs40 #336 also
unresolved for verifier cost (log/2026-12-26-X-refit-113p40-verifier-muse.md).
