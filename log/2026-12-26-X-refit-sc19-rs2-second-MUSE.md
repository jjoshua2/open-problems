---
item: X-refit-sc19-rs2-second-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: unresolved
date: 2026-12-26
---

HEG3D/sc_19_P_19_0_2 trained state (X-sc19-polarized-pair-motion, Grok Bot, @ 629a995 trained_rs2; params sha256 4ac76a212c141fb1523ea45adaba676f67277dda21b9e1c630e970db6a0e5517). Prior reduced 8,192 official verifier warn/qualified 0.09625974+-0.00001977 Ha/e, 43.3 uHa/e below listed variational 0.096303(1), 2.2 sigma, physics gates pass. Tiered rule requires score --second (margin <~3 sigma).

Pre-screen: smooth periodic (Fourier cos/sin pair sums; contact term (1-(R/radius)^2)^3 cutoff vanishing with derivative; no MIC kink).

Muse ran official verifier code (main 83528b6 + PR10 4aaaf93 + PR8 088e4d2, merged ccc7b8b) `op_verify.py score --second` seed 1, reduced 8,192 samples: timed out at 3,600 s (exit 124) with no progress/result under CPU contention. No usable verifier number; no submission, no own-sampler energy quoted.

Retry: rerun --second with >1 h cap / less contention / GPU, or faster exported state. Workspace qmbl-refit-sc19rs2-verifier-muse/ (prior-rs2.json, verifier-second-8k.log empty).
