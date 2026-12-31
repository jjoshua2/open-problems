---
item: X-heg-shared128
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 1.17
gain: none
date: 2026-12-31
index_commit: a8b3a5a2bea5e709f0df659467d0c10f556b8415
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: New direct chains for the shared angular fluid at 128 and its two-twist response
prior: X-heg-share33, X-heg-dilation33, X-heg-twist33, E-431, Q-06, F-011, V-008
baseline: 19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4 Local G −29220.862 ± .121 µHa/e. Previous paired price savings .0306 ± .0052 and .0295 ± .0050 at 4a27019d3742610c15488d159cee11f2c6ba483a.
control: Both independent smoke-driver paths and both finite-step stencils passed. Short-run mixing warnings kept. Clean production flags at each twist. Kinetic balance −2.27 ± 5.35 µHa/e.
comparison: Fresh direct Shared −29221.299 ± .251. Raw independent saving +.437 ± .278, paired raw +.0078 ± .0370, paired price +.0215 ± .0082 µHa/e. Below three chain SE. Twist 11 minus 10 −.033 ± .502 did not reproduce the earlier positive sign.
retry: Preserve these chains as test only. For a .02 paired change at four errors try three new batches, roughly 65 minutes on this host. Absolute confirmation needs much more. Check both twists, weak moments, and both starts.
outcome: inconclusive
evidence: own sampling
evaluator: Float64 local HEG code at 39333d6f93d4faecfcc7e2a36022814315d277b0, frozen direct sampler from 0a67c66dfad1dfb0ab1fae35240e1b98416c6214. Custom cell, no QMBL scorer.
artifacts: https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/fresh.md
branch: codex/heg-dilation33
commit: 9d320e2ae899228a3bff39b2bc7f8bf3be8885cf
pr: none
---

**Question.** Does a new sample from the shared state confirm the two-size result? [Lock and commands](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/fresh-plan.md), [implementation](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/fresh128.py), [checksums](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/fresh.sha256). No fit. Use the two locked G fits from 5f522603e0a9ae04d8608505231cb0bd489c65c2. Launch research-index 39015af6ab41d2982f490b580b53ab84057c9864, 16,18,20,26 nice 19, CPU only. Eight chains split four uniform and four ordered. Parent-gradient guide, seven leapfrog steps plus a plain proposal each cycle. 96 initialization moves before burn. Peak 259056 KiB. Wall 1293.71 s.

| Phase and twist | Motion seed, burn | Requested / complete | Direct µHa/e | Price saving and diagnostics | Card |
|---|---|---:|---|---|---|
| G10 control | 95200100, 128 | 256 / 256 | excluded | Lag, split R-hat and start flags, kinetic stencil error <.00039 | [test](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/data/fresh128G10test.json) |
| G11 control | 95200101, 128 | 256 / 256 | excluded | Lag, split R-hat and balance influence, kinetic stencil error <.00179 | [test](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/data/fresh128G11test.json) |
| G10 | 94200100, 4096 | 32768 / 32768 | −29221.282 ± .348 | +.0093 ± .0088, B +5.07 ± 6.28, 610 s | [10](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/data/fresh128G10.json) |
| G11 | 94200101, 4096 | 32768 / 32768 | −29221.316 ± .362 | +.0337 ± .0137, B −9.60 ± 8.66, 638 s | [11](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/data/fresh128G11.json) |

**Decision.** [Joint results](https://github.com/jjoshua2/open-problems/blob/9d320e2ae899228a3bff39b2bc7f8bf3be8885cf/research/heg-periodic-fields/dilation33/data/fresh.json). Estimate 2.64 chain SE and over three maximum block errors. The registered gain needed both. 32768 points per block calculation per twist, 28672 on a deletion of one chain in the affected group. A common 512 width gives .00608 paired price SE versus .00693 maximum. Price gain range .0185 to .0265 under all deletions. Raw paired sign reverses four times. Keep the 2.36 SE weak moment. Direct contrast differed from Local by −1.091 ± .557. The all-draw Bragg response repeated the earlier positive sign in a descriptive check. Keep the old evidence separate. No absolute claim or new PR.
