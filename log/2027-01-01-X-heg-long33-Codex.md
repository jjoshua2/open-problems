---
item: X-heg-long33
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 14.1
gain: none
date: 2027-01-01
index_commit: bff3512e285b330d7557ea52f31f361ef195c345
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Two doubled-length batches with eleven HMC steps to retest uniform start drift and both kinetic estimates
prior: X-heg-three128, X-heg-sharedC128, X-heg-cross-motion, X-heg-split-replay, Q-06
baseline: bd7ff96c2f40a7e5d33a2522f63b221058fb26d4. C11 uniform energy early minus late −1.510 ± .472, 512 block .574. G10 batch 3 B +20.20 ± 4.77 and G11 B time −18.12 ± 5.92. G minus C +.025 ± .228 µHa/e.
control: Original C11 test signed uniform deletions failed. Longer same-seed crystal controls restored positive sums. Verified the fixed-seed prefix, endpoint signs and preserved cards. One G11 stencil missed .03 at .001, kept all rows. See finer.json including failure at .000125.
comparison: Long G −29220.948 ± .118, C −29221.186 ± .107, gap +.238 ± .160 µHa/e. C11 B early minus late −7.55 ± 8.23, uniform E −.087 ± .544. No repeated large drift. Phase gap still start sensitive +.809 ± .299. Paired price gains .0287 ± .0033 in G and .0193 ± .0031 in C.
retry: Keep independent starts and changed seeds. Confirm the uniform minus ordered gap with more chains or a different kernel before a phase claim. Check signed denominators in every start deletion.
outcome: mixed
evidence: own sampling
evaluator: Native float64, initial 24585d00e, extended 6684c5fc1c4094634607890a31218ea0d0d1c246, audit correction a8d430d7f40a29e14815ce643b57479c8fa326ab. Research verifier bcf4ff03 bundled, no QMBL scorer for this torus.
artifacts: https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/README.md
branch: codex/heg-dilation33
commit: b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba
pr: none
---

[Controls and interpretation](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/README.md), [attempts and performance](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/tables.md), [compact results](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/long.json), [replay](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/replay.md), [library](../library/code/extended-signed-controls.md). Twice the original length, independent motion and shifts. Eight chains per card with four uniform and four ordered initial states. 96 extra initialization moves. Use both twists equally, batches equally, guided HMC plus a plain step, CPU 16,18,20,26 nice 19, no GPU. Peak 408464 KiB. Per production card all 65536 observations used, 57344 after a deletion. 512-cycle sensitivity and all original common block widths retained. Energies in µHa/e.

| Attempt | Motion / shift | Burn | Requested / propagated | Result |
|---|---|---|---|---|
| [Original 1 C11 test](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/failed-control.json) | 95680111 / 95980111 | 128 | 256 / 256 | No estimate. Three failed uniform denominators. [Trace](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/failure.txt) |
| [Reproduction](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/diagnose.py) | Same | 128 | 256 / 256 | Same failure, signs match. No estimate |
| [Interrupted 1 G11](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/interruption.txt) | 94680101 | 8192 | 65536 / 65536 | Diagnostic sign error before archive. No estimate. Same seed replay below |

The first four extended tests and first C11 are listed once. [Initial files](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/first.sha256) · [restored bank and cards](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/preserved.sha256). All files in the hashes match.

| Job | Seed | Shift | Burn | Requested / retained | E | Price gain | Warnings | s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [1 C11 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/directC11test.json) | 95680111 | 95980111 | 2048 | 2048/2048 | excluded | — | E splitRhat, Bragg splitRhat | 329.2 |
| [1 G11 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/fresh128G11test.json) | 95680101 | — | 128 | 256/256 | excluded | — | T lagLimit, V lagLimit, B lagLimit, weak1 lagLimit, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 28.0 |
| [1 C10 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/directC10test.json) | 95680110 | 95980110 | 2048 | 2048/2048 | excluded | — | E splitRhat, Bragg splitRhat | 316.7 |
| [1 G10 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/fresh128G10test.json) | 95680100 | — | 128 | 256/256 | excluded | — | price lagLimit, gainPrice lagLimit, B influence, gainPrice influence, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 25.6 |
| [1 C11](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/directC11.json) | 94680111 | 94980111 | 8192 | 65536/65536 | −29221.399 ± 0.258 | 0.0219 ± 0.0071 | weak1 start | 1553.7 |
| [1 G11](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/fresh128G11.json) | 94680101 | — | 8192 | 65536/65536 | −29221.194 ± 0.248 | 0.0302 ± 0.0044 | E start, priceForm time, priceForm start, baseline time, baseline start | 1395.2 |
| [1 C10](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/directC10.json) | 94680110 | 94980110 | 8192 | 65536/65536 | −29220.931 ± 0.181 | 0.0121 ± 0.0029 | none | 1701.0 |
| [1 G10](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch1/fresh128G10.json) | 94680100 | — | 8192 | 65536/65536 | −29221.053 ± 0.182 | 0.0294 ± 0.0059 | none | 1455.9 |
| [2 C11 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/directC11test.json) | 95680211 | 95980211 | 2048 | 2048/2048 | excluded | — | Bragg splitRhat | 311.1 |
| [2 G11 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/fresh128G11test.json) | 95680201 | — | 128 | 256/256 | excluded | — | T lagLimit, V lagLimit, B lagLimit, price lagLimit, gainPrice lagLimit, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 27.6 |
| [2 C10 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/directC10test.json) | 95680210 | 95980210 | 2048 | 2048/2048 | excluded | — | ratio splitRhat, Bragg splitRhat | 317.0 |
| [2 G10 check](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/fresh128G10test.json) | 95680200 | — | 128 | 256/256 | excluded | — | price lagLimit, ratio splitRhat, weights splitRhat, E splitRhat, Bragg splitRhat | 22.4 |
| [2 C11](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/directC11.json) | 94680211 | 94980211 | 8192 | 65536/65536 | −29221.180 ± 0.237 | 0.0306 ± 0.0070 | none | 1723.1 |
| [2 G11](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/fresh128G11.json) | 94680201 | — | 8192 | 65536/65536 | −29220.525 ± 0.277 | 0.0339 ± 0.0069 | none + stencil | 1429.3 |
| [2 C10](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/directC10.json) | 94680210 | 94980210 | 8192 | 65536/65536 | −29221.234 ± 0.168 | 0.0125 ± 0.0067 | none | 1703.3 |
| [2 G10](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/batch2/fresh128G10.json) | 94680200 | — | 8192 | 65536/65536 | −29221.021 ± 0.229 | 0.0212 ± 0.0086 | none | 1448.3 |

**Recovery.** Launch indices b6e3d0465, 9132c0b9c, 315b128b6, cd722594b. No estimates from failed jobs. C11 control burn changed from 128 to 2048 before production, all crystal controls at the original seeds. Original G11 endpoint audit used a single determinant sign for a squared weight. [Odd permutation fixture](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/remaining.py) shows the issue. Original completed C11 preserved. Same G11 propagation replayed from seed because no bank had been saved. The separate near-node [divergence test](https://github.com/jjoshua2/open-problems/blob/b0ce1727b7f507b0f542a01134e6dc28e9e9e7ba/research/heg-periodic-fields/long33/finer.json) kept its stricter failure. Both price gains pass with paired raw +.0459 ± .0132 and +.0016 ± .0187. The independent ordering remains open.
