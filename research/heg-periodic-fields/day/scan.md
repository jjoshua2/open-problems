# Direct triangular scan

The [later capped-fluid confirmation](findings.md) changes the 128/30 ranking. This table preserves the earlier frozen-node scan.

Entries are µHa per electron with one chain jackknife SE. P is fully polarized, S is the projected collinear stripe in the crystal or a doubly occupied spin singlet in the fluid, H is the half-polarized fluid, W is the normalized winding singlet. All labels use the final twist. A mean gives equal weight to 10 and 11. Column prefixes c and g denote the crystal and gas.

Use the first 32 test of the third crystal step for the scan. The [independent repeat](data/comparison3.json) and [pooled estimates](data/final32.json) are separate. At 64 the crystal uses two updates. The fluid received one update with the smaller density mesh. These budgets differ. At 30, 31 and 33 the nodes are transferred and the scalar density response is fitted separately on shared 32 samples. All displayed absolute energies use fresh direct chains at their own density. Winding costs share their parent chains.

## Energy

| rs | N | twist | cP | cS | cW | gP | gS | gH | gW |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 64 | 10 | −31919.25 ± 0.37 | −31911.87 ± 0.60 | −31910.72 ± 0.64 | −31916.67 ± 0.80 | −31878.47 ± 0.83 | −31885.92 ± 1.10 | −31903.29 ± 0.58 |
| 30 | 128 | 10 | −31905.76 ± 0.32 | −31898.70 ± 0.38 | −31901.56 ± 0.38 | −31898.79 ± 0.55 | −31848.19 ± 0.91 | −31853.96 ± 0.64 | −31891.45 ± 0.63 |
| 30 | 128 | 11 | −31905.54 ± 0.39 | −31898.41 ± 0.44 | −31901.80 ± 0.33 | −31897.94 ± 0.63 | −31846.92 ± 0.94 | −31852.64 ± 0.54 | −31892.24 ± 0.55 |
| 30 | 128 | mean | −31905.65 ± 0.25 | −31898.56 ± 0.29 | −31901.68 ± 0.25 | −31898.37 ± 0.42 | −31847.56 ± 0.65 | −31853.30 ± 0.42 | −31891.85 ± 0.42 |
| 31 | 64 | 10 | −30967.07 ± 0.42 | −30959.79 ± 0.55 | −30959.58 ± 0.57 | −30964.43 ± 0.75 | −30920.27 ± 0.77 | −30929.56 ± 0.81 | −30950.68 ± 0.79 |
| 31 | 128 | 10 | −30954.70 ± 0.31 | −30948.09 ± 0.44 | −30951.09 ± 0.32 | −30945.06 ± 0.51 | −30892.73 ± 0.80 | −30900.99 ± 0.64 | −30937.73 ± 0.49 |
| 31 | 128 | 11 | −30954.77 ± 0.33 | −30947.88 ± 0.41 | −30951.00 ± 0.31 | −30943.77 ± 0.48 | −30894.00 ± 0.67 | −30900.02 ± 0.92 | −30938.91 ± 0.49 |
| 31 | 128 | mean | −30954.73 ± 0.23 | −30947.98 ± 0.30 | −30951.04 ± 0.22 | −30944.41 ± 0.35 | −30893.36 ± 0.52 | −30900.50 ± 0.56 | −30938.32 ± 0.35 |
| 32 | 64 | 10 | −30071.48 ± 0.50 | −30063.31 ± 0.42 | −30064.17 ± 0.35 | −30065.94 ± 0.72 | −30021.92 ± 1.10 | −30032.13 ± 0.58 | −30052.65 ± 0.62 |
| 32 | 128 | 10 | −30059.57 ± 0.26 | −30052.90 ± 0.31 | −30056.32 ± 0.22 | −30047.36 ± 0.52 | −29994.30 ± 0.68 | −30001.13 ± 0.69 | −30040.72 ± 0.67 |
| 32 | 128 | 11 | −30059.72 ± 0.21 | −30052.59 ± 0.30 | −30056.24 ± 0.26 | −30046.37 ± 0.66 | −29994.79 ± 0.74 | −30002.57 ± 0.77 | −30041.69 ± 0.53 |
| 32 | 128 | mean | −30059.65 ± 0.17 | −30052.74 ± 0.21 | −30056.28 ± 0.17 | −30046.87 ± 0.42 | −29994.55 ± 0.50 | −30001.85 ± 0.52 | −30041.20 ± 0.43 |
| 33 | 64 | 10 | −29226.64 ± 0.48 | −29219.20 ± 0.46 | −29219.50 ± 0.47 | −29218.31 ± 0.77 | −29173.85 ± 0.74 | −29183.74 ± 0.94 | −29206.40 ± 0.46 |
| 33 | 128 | 10 | −29214.77 ± 0.28 | −29209.29 ± 0.23 | −29211.64 ± 0.32 | −29198.79 ± 0.54 | −29148.29 ± 0.74 | −29155.02 ± 0.80 | −29194.63 ± 0.42 |
| 33 | 128 | 11 | −29214.85 ± 0.33 | −29209.08 ± 0.30 | −29211.62 ± 0.28 | −29199.85 ± 0.42 | −29148.68 ± 0.70 | −29155.58 ± 0.68 | −29193.49 ± 0.55 |
| 33 | 128 | mean | −29214.81 ± 0.21 | −29209.18 ± 0.19 | −29211.63 ± 0.21 | −29199.32 ± 0.34 | −29148.48 ± 0.51 | −29155.30 ± 0.52 | −29194.06 ± 0.35 |

Positive gaps favor the subtracted state. The equal-twist winding comparison uses paired costs, while a single final twist compares independent parent banks.

## Matched energy gaps

| rs | N | twist | cS−cP | cW−cP | gP−cP | gP−cS | gP−cW | gW−cW |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 64 | 10 | 7.38 ± 0.71 | 8.53 ± 0.74 | 2.58 ± 0.88 | −4.80 ± 1.00 | −5.95 ± 1.02 | 7.42 ± 0.86 |
| 30 | 128 | mean | 7.09 ± 0.39 | 3.97 ± 0.03 | 7.28 ± 0.49 | 0.19 ± 0.51 | 3.31 ± 0.49 | 9.83 ± 0.49 |
| 31 | 64 | 10 | 7.29 ± 0.69 | 7.49 ± 0.71 | 2.65 ± 0.86 | −4.64 ± 0.93 | −4.84 ± 0.94 | 8.90 ± 0.97 |
| 31 | 128 | mean | 6.75 ± 0.37 | 3.69 ± 0.02 | 10.32 ± 0.42 | 3.57 ± 0.46 | 6.63 ± 0.42 | 12.72 ± 0.41 |
| 32 | 64 | 10 | 8.18 ± 0.65 | 7.32 ± 0.61 | 5.54 ± 0.88 | −2.63 ± 0.84 | −1.77 ± 0.80 | 11.52 ± 0.71 |
| 32 | 128 | mean | 6.91 ± 0.27 | 3.37 ± 0.02 | 12.78 ± 0.45 | 5.88 ± 0.47 | 9.41 ± 0.46 | 15.08 ± 0.46 |
| 33 | 64 | 10 | 7.44 ± 0.66 | 7.13 ± 0.67 | 8.32 ± 0.90 | 0.89 ± 0.89 | 1.19 ± 0.90 | 13.10 ± 0.66 |
| 33 | 128 | mean | 5.63 ± 0.29 | 3.18 ± 0.02 | 15.49 ± 0.40 | 9.86 ± 0.39 | 12.31 ± 0.40 | 17.57 ± 0.41 |

Positive savings mean the target-specific coefficients improved the square-root transfer. These paired differences share configurations with the absolute energies.

## Scalar response saving

| rs | N | twist | cP | cS | gP | gS | gH |
|---|---:|---:|---:|---:|---:|---:|---:|
| 30 | 64 | 10 | 0.10 ± 0.01 | 0.01 ± 0.02 | 0.15 ± 0.01 | 0.14 ± 0.01 | 0.28 ± 0.02 |
| 30 | 128 | mean | 0.07 ± 0.01 | 0.06 ± 0.01 | 0.16 ± 0.01 | 0.08 ± 0.01 | 0.24 ± 0.01 |
| 31 | 64 | 10 | 0.03 ± 0.01 | 0.00 ± 0.01 | 0.06 ± 0.00 | 0.04 ± 0.01 | 0.10 ± 0.01 |
| 31 | 128 | mean | 0.03 ± 0.00 | 0.02 ± 0.00 | 0.06 ± 0.00 | 0.04 ± 0.01 | 0.12 ± 0.00 |
| 33 | 64 | 10 | −0.01 ± 0.00 | 0.02 ± 0.01 | −0.04 ± 0.00 | −0.00 ± 0.00 | −0.06 ± 0.01 |
| 33 | 128 | mean | −0.01 ± 0.00 | −0.01 ± 0.00 | −0.05 ± 0.00 | −0.07 ± 0.01 | −0.11 ± 0.00 |

[Parameters, chain diagnostics and warnings](data/survey_full.json) cover 68 direct jobs. The automatic warning list flags absolute energy start or time differences, kinetic balance or regularized residuals exceeding two standard errors in an individual job. No job is removed solely for exceeding that threshold.
