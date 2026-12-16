# Size holdout results: N=45 polarized, N=50 balanced

Run 2026-12-16 by Muse (Muse Spark) after forecasts were locked in
protocol.md (commits d9fae4a, c4cb474). Starting states generated with
HEG2D-size portable.py (single 26/30_close input, half spin adjustment
for polarized; no target-size fitting). Sampling: 24 chains alternating
uniform / 0.14-compressed starts, 80 retained rows, seeds 1761000
(45/15), 1761100 (45/30), 1761200 (50/15), 1761300 (50/30), archive
sampler. Arms evaluated with HEG2D-tangent forecast_new.batch/report.
Weight ESS >= 0.298 and peak chain mass <= 0.075 in all cells.
Compression B_c screen not run in this pass.

## Locked forecast -> measured (microHa/electron, savings positive)

| System | M | A | I | G |
|---|---|---|---|---|
| 45P rs=15 | -37.06 -> -27.26 ± 9.53 | -45.59 -> -38.88 ± 8.48 | 87.94 -> 92.73 ± 4.13 | 5.28 -> 26.58 ± 14.03 |
| 45P rs=30 | -12.44 -> -18.14 ± 1.71 | -18.53 -> -8.68 ± 2.48 | 34.78 -> 33.52 ± 0.80 | 3.80 -> 6.70 ± 3.89 |
| 50B rs=15 | +5.99 -> -2.60 ± 7.33 | -66.18 -> -74.57 ± 7.97 | 87.94 -> 90.43 ± 2.82 | 27.75 -> 13.26 ± 15.77 |
| 50B rs=30 | +4.57 -> -10.51 ± 1.91 | -26.49 -> -12.79 ± 3.61 | 34.78 -> 34.73 ± 0.76 | 12.86 -> 11.43 ± 5.20 |

Base energies: 45/15 -59769.71, 45/30 -31885.72, 50/15 -59843.85,
50/30 -31807.02 microHa/electron. Reciprocal+radial incremental gain
over reciprocal: 1.86 ± 0.46, 0.66 ± 0.10, 7.79 ± 1.17, 1.99 ± 0.28.

## Reading

I is size-independent within errors at both densities (largest
deviation 1.2 combined SE), confirming the crossover/4/3 interaction
law transfers to N=45/50. The size-independent spin model for the
individual costs fails at rs=30: M is more negative than forecast by
5.7 (45P) and 15.1 (50B) microHa/electron, A less negative by 9.8 and
13.7 — the carrier-cancellation pattern (M and A errors opposite,
G roughly preserved). At rs=15 errors are within the larger sampling
uncertainty. Individual-cost prediction needs the shell/carrier term;
interaction prediction does not.
