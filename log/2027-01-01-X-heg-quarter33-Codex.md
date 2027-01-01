---
item: X-heg-quarter33
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 5.1
gain: none
date: 2027-01-01
index_commit: 3c5d36b2bf6780e308929508600ebda2d7500c46
system: HEG2D polarized floating crystal on triangular research torus N128 rs33 final twist 11
method: Restore 11 leaps at the stronger guide and repeat signed kinetic, raw and paired gain contrasts on independent seeds, including quarters
prior: Q-06, X-heg-three128, X-heg-long33, X-heg-response33, X-heg-shape33, X-heg-strong33
baseline: Shape at ca7bade0200810ac3be072fa60d91bef381dbb7e. C11 early minus late price gain +.05056 ± .01408, block .01730, kinetic balance contrast −2.51 ± 4.24 µHa/e. Historical Shared warning −52.10 ± 14.73.
control: Same Shape, mixed starts, 8192 burn, 12288 retained in 8 chains twice. Full signed checks on 6 extreme rows, 2575 signed directional checks. One sensitivity validation caught a group axis error and passed after correction.
comparison: Fresh gainPrice time +.00088 ± .02013 with .01954 block SE. B time −5.08 ± 6.47 with 6.91 block SE. Direct energy −29221.480 ± .115 with .130 block SE. Raw gain early minus late +.07586 ± .03621 with .04374 block SE.
retry: Prespecify raw weak-identity drift, equal-length C10 and C11 and a randomized burn comparison. The strong guide and time span changed together.
outcome: mixed
evidence: own sampling
evaluator: Native 0beddc78b113e64b01ec34439e5965db386f5c62 with research-stable 70050a3a and upstream 83528b6f checked. No QMBL row.
artifacts: https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/README.md
branch: codex/heg-dilation33
commit: 1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad
pr: none
---

[Study](https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/README.md) · [Protocol](https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/plan.md) · [Replay](https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/replay.md) · [Compact results](https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/summary2.json) · [Decomposition](../library/formulas/signed-time-contributions.md)

| Attempt | Result in µHa/e |
|---|---|
| First new C11 | Price time +.01498 ± .02607. B time +.99 ± 7.45. Baseline and price-form start warning retained. |
| Second new C11 | Price time −.01323 ± .03067. B time −11.15 ± 10.58. |
| Registered test | No replication at three chain and block errors. Cost term changed less than .00013. Old shift concentrated on ordinary positive rows. |
| Descriptive after-test | Direct raw time difference positive on all five C11 runs. Equal-run mean +.08888 ± .02641 with .03189 block SE. Below the three-block threshold. No change to the matched cell estimate. |

Absolute and paired estimates have different uncertainty. Reconfirmed Shape relative to Response on this cell by .12536 ± .02856 raw and .13710 ± .01040 by price. No new parameters. Neither the ancestral large kinetic warning nor the weaker price shift identifies a cause of bias. All trajectories retained. Four CPU cores 16,18,20,26 pinned nice 19, peak under .6 GiB on this assignment. The 2.12.0 verifier update arrived between studies. It changes spin-chain workflows, with no scorer for this triangular research cell.

### Cross-study replay, 22:25 UTC

The [handoff](https://github.com/jjoshua2/open-problems/blob/7a2d0bf23a489b20f1502ed822d022fb616f0c68/research/heg-periodic-fields/quarter33/handoff.md) and [one-command replay](https://github.com/jjoshua2/open-problems/blob/7a2d0bf23a489b20f1502ed822d022fb616f0c68/research/heg-periodic-fields/quarter33/check_all.sh) are at 7a2d0bf23a489b20f1502ed822d022fb616f0c68. In a clean Git export without work/ all seven compact checks passed in 6.38 seconds on one pinned CPU, peak 66348 KiB. The [independent reducer](https://github.com/jjoshua2/open-problems/blob/7a2d0bf23a489b20f1502ed822d022fb616f0c68/research/heg-periodic-fields/quarter33/overview.py) reproduced signed means and chain errors from 58 distinct production cards, 3,735,552 observations. This is an arithmetic and provenance check on the same observations. It adds no statistical weight. The two fresh C11-only batches are excluded from the four-cell gap. See [hashes, counts and seed labels](https://github.com/jjoshua2/open-problems/blob/7a2d0bf23a489b20f1502ed822d022fb616f0c68/research/heg-periodic-fields/quarter33/overview.json).

At 22:28 UTC the [final clean replay](https://github.com/jjoshua2/open-problems/blob/7b17d53b39108b7fa598e4c07e9f4baa28a7f3fd/research/heg-periodic-fields/quarter33/check_all.sh) also passed six [in-memory negative controls](https://github.com/jjoshua2/open-problems/blob/7b17d53b39108b7fa598e4c07e9f4baa28a7f3fd/research/heg-periodic-fields/quarter33/test_overview.py), including a changed chain error at fixed total numerator, in 6.80 s. Code 7b17d53b39108b7fa598e4c07e9f4baa28a7f3fd. No new draws.
