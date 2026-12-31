---
item: X-heg-share33
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 0.71
gain: none
date: 2026-12-31
index_commit: d8bb77218389904ec1f485ba19f1f0e3de5b6d20
system: HEG2D polarized triangular research tori N64 and N128 rs33 twists 10 and 11
method: Bidirectional transfer and a shared half-sum of the locked angular corrections on the 33 parents
prior: X-heg-dilation33, X-heg-range-direct, E-431, Q-06, F-011
baseline: 19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4 frozen Carry and Local. Four fits at 5f522603e0a9ae04d8608505231cb0bd489c65c2. No additional training.
control: All source energies and forward Local holdout gains reproduced. Paired deletion and independent signed stencil checks passed including the four most influential positions.
comparison: Shared over Local, G and C in µHa/e at 64 on Carry 2 +.0212 ± .0052 and +.0181 ± .0047, on Local 0 +.0174 ± .0052 and +.0186 ± .0039. At 128 on Carry 2 +.0306 ± .0052 and +.0232 ± .0067, on Local 0 +.0295 ± .0050 and +.0229 ± .0037.
retry: Test the pooled coefficients on new paths. Compare with a same-size two-fit average at fixed total training cost to distinguish a transfer gain from reduced noise.
outcome: mixed
evidence: reweighted
evaluator: Native double signed angular gradient identity, frozen ce4c4d04864f63f9da2b91b509b40709294f3b5b. No matching leaderboard task.
artifacts: https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share.md
branch: codex/heg-dilation33
commit: 4a27019d3742610c15488d159cee11f2c6ba483a
pr: none
---

**Question.** Does the fitted increment transfer? [Protocol](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share-plan.md) and [replay](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/share.md#diagnostics-and-replay). Apply the other size's coefficients with per-electron centering or the exact half-sum before the .45 cap. Re-evaluate the two previously sampled test sources in order with share33.py carry then local. Use CPU float64 on 16,18,20,26 nice 19, 12 chains × 4096 after burn 4096 per row, 96 initialization sweeps, ordinary Carry 2 and parent-gradient guided Local 0. Mixed HMC and plain proposals, same signed projection. Seeds below include any translation seed. Peak RSS 275148 KiB. Total 911 s. Launch index bcacb4e2c4209053221acec12901611280f94a70. No new samples and no PR change.

| Target, phase, twist, source | Seed / shift | Requested / replayed | Shared over Local (µHa/e) | Other over Local (µHa/e) | Warnings and time | Card |
|---|---|---:|---:|---:|---|---|
| 64 G 10 carry 2 | 93002000 | 49152 / 49152 | +0.0204 ± 0.0065 | -0.0413 ± 0.0131 | clear, 40.2 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry64G10.json) |
| 64 G 11 carry 2 | 93002001 | 49152 / 49152 | +0.0220 ± 0.0082 | -0.0378 ± 0.0165 | clear, 34.4 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry64G11.json) |
| 64 C 10 carry 2 | 93002010 / 93302010 | 49152 / 49152 | +0.0184 ± 0.0059 | -0.0411 ± 0.0117 | clear, 29.8 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry64C10.json) |
| 64 C 11 carry 2 | 93002011 / 93302011 | 49152 / 49152 | +0.0179 ± 0.0074 | -0.0425 ± 0.0148 | clear, 76.0 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry64C11.json) |
| 128 G 10 carry 2 | 93002100 | 49152 / 49152 | +0.0306 ± 0.0060 | -0.0195 ± 0.0119 | clear, 71.0 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry128G10.json) |
| 128 G 11 carry 2 | 93002101 | 49152 / 49152 | +0.0306 ± 0.0085 | -0.0201 ± 0.0170 | clear, 69.2 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry128G11.json) |
| 128 C 10 carry 2 | 93002110 / 93302110 | 49152 / 49152 | +0.0178 ± 0.0095 | -0.0414 ± 0.0191 | influence, 98.4 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry128C10.json) |
| 128 C 11 carry 2 | 93002111 / 93302111 | 49152 / 49152 | +0.0287 ± 0.0093 | -0.0199 ± 0.0185 | clear, 54.3 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharecarry128C11.json) |
| 64 G 10 local 0 | 93100000 | 49152 / 49152 | +0.0242 ± 0.0070 | -0.0335 ± 0.0138 | clear, 46.2 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal64G10.json) |
| 64 G 11 local 0 | 93100001 | 49152 / 49152 | +0.0105 ± 0.0077 | -0.0604 ± 0.0155 | clear, 28.5 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal64G11.json) |
| 64 C 10 local 0 | 93100010 / 93400010 | 49152 / 49152 | +0.0106 ± 0.0053 | -0.0576 ± 0.0106 | influence, 31.8 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal64C10.json) |
| 64 C 11 local 0 | 93100011 / 93400011 | 49152 / 49152 | +0.0265 ± 0.0057 | -0.0253 ± 0.0113 | influence, 32.0 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal64C11.json) |
| 128 G 10 local 0 | 93100100 | 49152 / 49152 | +0.0266 ± 0.0077 | -0.0281 ± 0.0153 | start, 57.7 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal128G10.json) |
| 128 G 11 local 0 | 93100101 | 49152 / 49152 | +0.0325 ± 0.0062 | -0.0156 ± 0.0124 | start, 51.4 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal128G11.json) |
| 128 C 10 local 0 | 93100110 / 93400110 | 49152 / 49152 | +0.0282 ± 0.0048 | -0.0205 ± 0.0096 | time, 67.4 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal128C10.json) |
| 128 C 11 local 0 | 93100111 / 93400111 | 49152 / 49152 | +0.0176 ± 0.0057 | -0.0417 ± 0.0115 | clear, 83.7 s | [card](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharelocal128C11.json) |

**Decision.** [Means and both twists](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/shared.json). Only sharing beats Local for both phases at both sizes, with >.01 and >3 chain and maximum block SE independently on both equal-twist sources. The other fit alone loses decisively against Local on both 64 trials. None of the 192 deletions reverses the mean sharing gain. Minimum effective weight fraction .532, minimum mean sign .957. Peak influence .192. Keep [all four point checks](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/sharepoints.json) and 128 start and time warnings. The [additional prediction](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/midpoint-plan.md) made after seeing the first bank was supported on the other. The squared-gradient term accounts for 99–100.1% of [the midpoint benefit](https://github.com/jjoshua2/open-problems/blob/4a27019d3742610c15488d159cee11f2c6ba483a/research/heg-periodic-fields/dilation33/data/midpoint.json) over the average of the endpoint energies on Local. At 128 the extra fluid versus crystal saving over their own fits was .0067 ± .0062 on Local. No phase conclusion, new absolute precision or submission.
