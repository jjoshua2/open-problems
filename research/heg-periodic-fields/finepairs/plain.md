# Independent plain check of the 21-electron polarized square

[Both full samplers passed](data/plain/summary.json) at **−32062.811 ± .099 µHa per electron**, with 0.708 combined standard errors between them. This is a research measurement at radius 30. It is .294 ± .145 higher than the [earlier starFine research pair](../window21/data/pairstarFine/summary.json) on c33ce403. Keep the two protocols separate. The prior [synthetic stress discrepancy and controlled comparisons](../window21/curvature.md) still apply. The archived checkpoint was frozen before these four new seeds were reserved. No training used these draws.

[Research-index](https://github.com/jjoshua2/open-problems/tree/a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c) pinned research 2.10.0 at 248067cfa4da20afa2d92c50c1670c1254aa2b9b. [Plan](data/plain/plan.json), [inputs](data/plain/input.sha256), [entry](data/plain/entry.json) and [audit](data/plain/audit.json) record the instance, weights, state, execution and resources. Speedups off, no external kernel or reported fallback, one worker, chunk 2, full float64 CPU, 128 chains × 512 draws after burn, 21 moves per draw. All ten physics checks passed on each sampler. All 128 squeezed starts dissolved on each, at an extra cost of 30.1 and 81.4 seconds. No unreliable-sigma, skipped or nonfinite fields were reported. Both samplers have tail warnings and the second has an R-hat warning.

| Card | Seed | Burn moves | Energy ± SE | Variance | ESS bulk / tail | IAT | Halves z | Kinetic z | Hill | Max R-hat | Wall s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [All-electron](data/plain/first.json) | 9122961 | 2000 | −32062.876 ± .136 | 771.0 | 37230 / 42219 | 1.57 | .21 | .86 | 2.30 | 1.0088 | 7990 |
| [One-electron](data/plain/second.json) | 9122962 | 42000 | −32062.735 ± .146 | 692.8 | 29332 / 36117 | 1.99 | −.07 | .79 | 2.25 | 1.0115 | 3590 |

Kinetic z is the verifier's estimator discrepancy in SE. On 256 points each, the largest stored versus independently evaluated kinetic discrepancies were .000924 and .000807 µHa/e respectively. Bulk ESS/s was 4.66 and 8.17. Elapsed pair time including setup and closing checks was 12009.6 s at 6.00 CPU core hours and peak process-tree RSS 2.13 GB. Variance units are (µHa/e)².

## Stable residuals

With 64 held-out chains per sampler the following test slopes have the same sign and exceed three chain errors separately. Units are µHa/e per training SD of log amplitude. These are marginal diagnostics from multiple overlapping tests.

| Band | All-electron | One-electron |
|---|---:|---:|
| charge 7 | −1.887 ± .296 | −1.615 ± .351 |
| charge 8 | +2.581 ± .304 | +2.182 ± .324 |
| charge 9 | −2.904 ± .320 | −2.601 ± .385 |
| charge 10 | +2.026 ± .364 | +1.822 ± .429 |
| charge 12 | +2.095 ± .336 | +1.432 ± .363 |
| triad 23,25,26,29 | +1.488 ± .322 | +1.479 ± .357 |

The alternating charge slopes reproduce the old pattern. The [previous finite-step price](../window21/curvature.md#what-is-the-remaining-fourier-signal-worth) explains why even large slopes in SE may save little. Test changes in the gradient metric with independent fitting and holdout data before proposing new weights. Run `python3 -B finepairs/compare.py --plain-only` from the research root for the arithmetic and provenance checks.
