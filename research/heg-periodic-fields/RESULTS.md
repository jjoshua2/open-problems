# Energy comparisons

All figures are µHa per electron with estimated one-standard-error sampling uncertainty. Positive gains lower the energy. No row cleared the frozen uniform compression condition. See the [diagnostics](README.md#compression-and-sampling) before using any result.

## Frozen transfers

| N, radius | Gain vs Grok | Gain vs base | Direct new energy | Reweighted new energy | Weight ESS fraction | Uniform max B | Equilibrium max B |
|---|---:|---:|---:|---:|---:|---:|---:|
| [14, 40](results/14_40.json) | 28.93 ± 0.58 | 57.79 ± 0.72 | [-17800.72 ± 4.18](results/14_40_direct.json) | -17800.34 ± 1.42 | 0.704 | 10.27 | -3.73 |
| [14, 70](results/14_70.json) | 108.48 ± 0.61 | 135.85 ± 0.72 | [-10675.94 ± 0.92](results/14_70_direct.json) | -10675.58 ± 0.86 | 0.533 | 10.44 | -2.09 |
| [14, 90](results/14_90.json) | 134.31 ± 0.81 | 161.19 ± 0.90 | [-8406.43 ± 1.00](results/14_90_direct.json) | -8406.43 ± 0.96 | 0.493 | 10.33 | 0.54 |
| [26, 10](results/26_10.json) | 71.35 ± 2.29 | 134.75 ± 2.69 | [-85470.30 ± 5.45](results/26_10_direct.json) | -85473.55 ± 6.05 | 0.809 | 15.52 | -10.53 |
| [26, 30](results/26_30.json) | -0.74 ± 0.69 | 62.58 ± 0.88 | [-31914.87 ± 1.42](results/26_30_direct.json) | -31913.29 ± 1.34 | 0.537 | 33.81 | -23.69 |
| [42, 30](results/42_30.json) | 3.62 ± 0.69 | 60.65 ± 0.71 | [-31900.91 ± 1.14](results/42_30_direct.json) | -31901.61 ± 0.91 | 0.566 | 69.83 | -82.10 |
| [21, 20](results/21_20.json) | -5.21 ± 0.12 | 27.20 ± 0.35 | [-46483.51 ± 1.08](results/21_20_direct.json) | -46483.80 ± 0.81 | 0.924 | 17.75 | -10.77 |
| [21, 40](results/21_40.json) | -4.16 ± 0.17 | 29.91 ± 0.26 | [-24492.96 ± 0.54](results/21_40_direct.json) | -24491.80 ± 0.45 | 0.824 | 23.69 | -21.15 |
| [37, 20](results/37_20.json) | -7.50 ± 0.25 | 25.61 ± 0.52 | [-46308.63 ± 1.22](results/37_20_direct.json) | -46308.11 ± 0.79 | 0.766 | 35.99 | -50.72 |

## Development cells evaluated on fresh chains

| N, radius | Gain vs Grok | Gain vs base | Direct new energy | Reweighted new energy | Weight ESS fraction | Uniform max B | Equilibrium max B |
|---|---:|---:|---:|---:|---:|---:|---:|
| [14, 30](results/14_30.json) | 23.51 ± 0.97 | 44.73 ± 1.09 | [-22928.48 ± 2.79](results/14_30_direct.json) | -22928.19 ± 2.28 | 0.803 | 8.34 | -4.88 |
| [14, 60](results/14_60.json) | 88.62 ± 0.67 | 116.33 ± 0.85 | [-12325.60 ± 0.94](results/14_60_direct.json) | -12324.61 ± 1.02 | 0.545 | 10.52 | -4.86 |
| [14, 80](results/14_80.json) | 120.49 ± 0.79 | 151.29 ± 0.96 | [-9409.53 ± 0.95](results/14_80_direct.json) | -9407.15 ± 0.93 | 0.512 | 10.38 | -2.72 |
| [26, 20](results/26_20.json) | 4.07 ± 0.77 | 90.04 ± 1.58 | [-46321.75 ± 1.99](results/26_20_direct.json) | -46323.28 ± 2.91 | 0.624 | 28.06 | -17.89 |
| [42, 20](results/42_20.json) | 33.65 ± 0.55 | 88.16 ± 0.93 | [-46317.54 ± 1.59](results/42_20_direct.json) | -46321.07 ± 1.71 | 0.639 | 59.85 | -71.63 |
| [21, 30](results/21_30.json) | -2.88 ± 0.09 | 26.16 ± 0.26 | [-32043.74 ± 0.75](results/21_30_direct.json) | -32043.51 ± 0.63 | 0.876 | 21.96 | -15.25 |
| [37, 30](results/37_30.json) | 8.54 ± 0.16 | 48.42 ± 0.49 | [-31957.74 ± 0.61](results/37_30_direct.json) | -31957.63 ± 0.79 | 0.670 | 33.82 | -54.52 |

## Fitted 3D spectral addition

The last fit uses separate coordinates and local energies at each radius. The estimated total adds two paired gains from independent sampling streams with standard errors combined in quadrature, conditional on the chosen models. Direct energies use a third stream. Each combined trial failed the uniform compression condition.

| Radius | Gain vs field | Total gain vs Grok | Direct combined energy | Reweighted combined energy | Uniform max B | Equilibrium max B |
|---|---:|---:|---:|---:|---:|---:|
| [30](results/combined30.json) | 0.45 ± 0.04 | 23.96 ± 0.97 | -22925.69 ± 2.56 | -22931.55 ± 2.79 | 8.25 | -3.23 |
| [40](results/combined40.json) | 1.36 ± 0.13 | 30.28 ± 0.60 | -17802.78 ± 1.45 | -17800.95 ± 1.42 | 10.00 | -4.92 |
| [60](results/combined60.json) | 6.31 ± 0.24 | 94.93 ± 0.71 | -12330.78 ± 0.92 | -12331.68 ± 0.85 | 10.57 | -4.04 |
| [70](results/combined70.json) | 17.96 ± 0.41 | 126.44 ± 0.74 | -10693.43 ± 0.85 | -10693.18 ± 1.01 | 10.44 | -4.81 |
| [80](results/combined80.json) | 31.95 ± 0.54 | 152.44 ± 0.95 | -9441.24 ± 0.90 | -9440.71 ± 0.98 | 10.38 | -6.25 |
| [90](results/combined90.json) | 44.00 ± 0.58 | 178.31 ± 1.00 | -8450.04 ± 0.83 | -8450.29 ± 0.97 | 10.33 | -2.42 |

## Projection from 26 electrons in 2D to 14 in 3D

| Radius | Raw gain vs base | Projected gain vs base | Projected gain vs Grok | Predicted scale | Fitted scale | Uniform max B | Equilibrium max B |
|---|---:|---:|---:|---:|---:|---:|---:|
| [40](results/bridge40.json) | -38.96 | 33.34 ± 0.68 | 4.74 ± 0.33 | 0.706 | 0.668 | 9.71 | -1.17 |
| [70](results/bridge70.json) | -39.24 | 46.93 ± 0.68 | 19.49 ± 0.57 | 1.382 | 1.386 | 10.12 | -3.65 |
| [90](results/bridge90.json) | -46.74 | 49.46 ± 0.97 | 23.51 ± 0.89 | 1.869 | 1.825 | 10.16 | -4.08 |

## Short target refits after a loss

The selected four 2D cases each used 12,288 labeled training frames, followed by 32,768 new comparison frames. [Diagnostics](results/recovery.json)

| N, radius | Gain vs Grok | Gain vs first transfer |
|---|---:|---:|
| 21, 20 | -4.15 ± 0.27 | 1.13 ± 0.09 |
| 21, 40 | -0.87 ± 0.21 | 3.77 ± 0.16 |
| 37, 20 | 4.25 ± 0.30 | 11.01 ± 0.36 |
| 26, 30 | 6.04 ± 0.77 | 4.15 ± 1.22 |
