---
item: X-refit-21p5-ext49-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D square_21_P_21_0_5
outcome: inconclusive
evidence: own sampling
pr: 252 (untouched)
---

Ext49 seeded exactly zero-padded from PR #252 packaged 35-param state; parity dE max 1.1e-10 uHa/e, dla 1.2e-14, signs match. rng_u correct.

Banks 128x512: r0 -146374.27+-9.51 sd905.0; SR step radius0.008 reweighted gain 24.7 (ESS~1) but fresh r1 bank -146377.63+-8.23 sd852.1, essentially packaged -146377.06+-3.05; r2 bank -146375.12+-6.87, reweighted candidates all negative gain. No resolved gain, gate not met; #252 untouched, no submission. Reweighted SR gains at rs5 do not transfer across banks (gradient noise/Hessian).

Retry: much larger banks with held-out selection, linear method, or pair-motion.
