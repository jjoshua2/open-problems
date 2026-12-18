# Prospective projected-derivative test at 45P: result

Run 2026-12-18 by Muse after lock commits 3847ea0/89fff23 (forecasts locked
before target construction/sampling). Target 45P rs=35, portable single-source
normalized compensation, seed 1763000, 24 chains, 80 rows.
Base energy -27615.03 microHa/electron; min arm ESS 0.239, peak chain mass
0.073. Compression screen on 48 configs: worst B_c = -1370.5 (c=0.14),
-568.0 (c=0.5), -143.2 (c=0.85) — pass.

## Forecast -> measured (M, A, I, G) microHa/electron

Measured: M -28.10 ± 1.91, A +11.35 ± 3.84, I 30.15 ± 0.75, G 13.41 ± 5.70.

| Rule | M | A | I | G | (M,A) MAE |
|---|---|---|---|---|---|
| Constant ratios | -22.38 | 4.68 | 28.01 | 10.32 | 6.19 |
| Full derivative | -24.06 | 12.94 | 28.01 | 16.89 | 2.81 |
| Projected (1,-1,0) | -27.35 | 9.65 | 28.01 | 10.32 | 1.23 |

Primary endpoint met: projected MAE (1.23) < full (2.81) < constant (6.19),
matching the retrospective ordering at a new size and untouched density.
Secondary tolerances (15,15,3) passed by all rules for M/A; I error 2.14
within 3 (oscillator I* common to all). G: projected/constant 10.32 vs
measured 13.41 ± 5.70; full 16.89 — residual within errors either way.

One cell, one size: extends the projection's tested range, does not prove
the (1,-1,0) structure universally. Sampling errors on A/G are large;
MAE differences are point-estimate comparisons.
