---
item: X-refit-sc19-rs12-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-26
---

Packaged the verifier-passed but unentered sc19 rs1 theory state (X-sc19-polarized-pair-motion, Grok Bot) as upstream PR #527. Energy from official verifier code only: op_verify.py score v1.14.3 seed 1, 65,536 samples, 1.04614336+-0.00001880 Ha/e, status pass qualified True, all physics gates pass incl kinetic_paths/compression, 98.1 uHa/e below listed variational 1.0462415(25), 5.2 sigma, so no --second under tiered rule. Muse reduced 16,384 rerun timed out 2400 s under contention, no result, disclosed in entry, not quoted. CI validate SUCCESS, mergeable.

rs2 trained state not submitted: prior reduced 8,192 verifier warn/qualified 0.09625974+-0.00001977, 43.3 uHa/e below listed but only 2.2 sigma, so tiered rule requires score --second before submission; unresolved (Muse) pending that run (CPU-expensive, ~40 min at 16k under contention).
