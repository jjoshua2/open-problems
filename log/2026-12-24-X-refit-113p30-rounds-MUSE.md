---
item: X-refit-113p30-rounds-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D square_113_P_113_0_30
outcome: helped
evidence: own sampling
pr: 358 (corrected in place)
---
rng_u denominator in inherited kernel was 10x too large (u in [0,0.1]); #358 original -32040.6 invalid. Fixed: seed -31696.5+-14.8, SR rounds -31761.7, -31841.2, -31841.1+-9.9 (submitted r3), r4 fresh -31826.9. 19.6 below listed, 10.8 above rival #155. Audit other ext49 kernels for same bug. Retry: larger banks/better sampler, iterated backflow.
