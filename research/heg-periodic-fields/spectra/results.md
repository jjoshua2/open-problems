# Numerical appendix

Differences in µHa per electron use positive savings. Each reference state is identified in the [methods](README.md). Errors are one chain-based SE at fixed parameters. Percentages in the reweighting columns measure weight concentration before serial correlation.

## Direct samples

The last three columns are signed standard-error units. Bold marks absolute values above two.

| State | Chains × saves | Energy | Local SD | Start | Time | Kinetic |
|---|---|---|---|---|---|---|
| [P25S74](data/P25S74.json) | 16 × 640 | -31902.19 ± 1.82 | 105.0 | 0.46 | 0.11 | 1.63 |
| [P25S114](data/P25S114.json) | 16 × 640 | -31883.95 ± 1.16 | 92.4 | **-3.40** | 0.35 | -0.30 |
| [P25S114repeat](data/P25S114repeat.json) | 24 × 832 | -31882.32 ± 0.71 | 92.1 | -1.65 | -0.66 | 1.53 |
| [extendedS74](data/extendedS74.json) | 16 × 640 | -31904.19 ± 1.64 | 107.2 | -1.42 | -1.20 | -0.41 |
| [extendedS114](data/extendedS114.json) | 16 × 640 | -31891.73 ± 1.45 | 82.9 | 1.81 | -0.39 | 1.51 |
| [combo0](data/combo0.json) | 16 × 768 | -8462.72 ± 0.57 | 43.1 | -0.78 | -0.07 | 1.26 |
| [combo1](data/combo1.json) | 16 × 768 | -8463.03 ± 0.36 | 42.2 | 0.51 | -1.75 | 0.33 |
| [refB90](data/refB90.json) | 16 × 768 | -8460.74 ± 0.35 | 42.4 | 0.63 | -1.48 | 1.41 |
| [DsoftB90](data/DsoftB90.json) | 16 × 640 | -8463.09 ± 0.46 | 41.6 | -1.71 | 0.05 | **3.00** |
| [DsoftB90repeat](data/DsoftB90repeat.json) | 16 × 848 | -8462.88 ± 0.52 | 41.1 | 1.57 | -0.06 | 1.42 |
| [testB75](data/testB75.json) | 8 × 352 | -10006.42 ± 1.17 | 55.3 | 0.72 | 1.28 | **2.62** |
| [testB100](data/testB100.json) | 8 × 352 | -7672.39 ± 0.83 | 36.7 | -0.85 | 0.35 | 1.61 |
| [testF34](data/testF34.json) | 8 × 352 | -28387.03 ± 2.65 | 108.3 | 1.75 | 0.28 | -0.57 |
| [testS40](data/testS40.json) | 8 × 352 | -24369.76 ± 1.01 | 63.7 | **2.98** | 0.35 | 0.53 |

## Positive amplitude ratios

Extended models use the g state as reference, P25 also uses g, and Dsoft uses the combined Gaussian and additional backflow. Repeats share the forward calculation.

| State | Forward | Reverse | Equal mean | Forward ESS | Reverse ESS |
|---|---|---|---|---|---|
| [P25S74](data/verifyP25S74.json) | 9.168 ± 0.776 | 7.744 ± 0.425 | 8.456 ± 0.442 | 90.0% | 90.5% |
| [P25S114](data/verifyP25S114.json) | 7.704 ± 0.382 | 8.182 ± 0.202 | 7.943 ± 0.216 | 91.0% | 92.4% |
| [P25S114repeat](data/verifyP25S114repeat.json) | 7.704 ± 0.382 | 7.749 ± 0.230 | 7.726 ± 0.223 | 91.0% | 92.7% |
| [DsoftB90](data/verifyDsoftB90.json) | 0.253 ± 0.021 | 0.283 ± 0.047 | 0.268 ± 0.026 | 99.6% | 99.6% |
| [DsoftB90repeat](data/verifyDsoftB90repeat.json) | 0.253 ± 0.021 | 0.344 ± 0.029 | 0.299 ± 0.018 | 99.6% | 99.5% |
| [extendedS74](data/extcheckS74.json) | 10.419 ± 0.444 | 9.939 ± 0.647 | 10.179 ± 0.393 | 85.6% | 85.6% |
| [extendedS114](data/extcheckS114.json) | 15.864 ± 1.917 | 17.920 ± 0.653 | 16.892 ± 1.013 | 65.7% | 65.2% |

## Spectral shrinkage on each stored update

Each line starts from the original trajectory. GS is one pass with the same curvature. The rightmost column uses the smaller of the pre- and post-shrinkage step limits, on the four selected fluid trajectories.

| State step | ρ | Joint | GS | Difference only | Shrunk | Shrunk minus joint | Cap first |
|---|---|---|---|---|---|---|---|
| [F30 1](data/svdF300.json) | 0.86 | 4.21 ± 1.22 | 4.35 ± 1.83 | 4.70 ± 1.47 | 4.39 ± 1.26 | 0.19 ± 0.04 | 3.23 ± 0.82 |
| [F30 2](data/svdF301.json) | 0.953 | -0.67 ± 0.80 | -0.60 ± 2.02 | -0.67 ± 0.62 | -0.60 ± 0.84 | 0.07 ± 0.04 | -0.21 ± 0.44 |
| [F30 3](data/svdF302.json) | 0.975 | -2.88 ± 1.38 | -3.43 ± 1.62 | -3.09 ± 1.31 | -2.85 ± 1.40 | 0.03 ± 0.03 | -0.15 ± 0.17 |
| [F32 1](data/svdF320.json) | 0.896 | 3.21 ± 0.64 | 2.29 ± 0.13 | 3.47 ± 0.46 | 3.56 ± 0.43 | 0.35 ± 0.27 | 2.39 ± 0.23 |
| [F32 2](data/svdF321.json) | 0.884 | 2.02 ± 0.54 | 1.62 ± 0.24 | 1.27 ± 0.50 | 0.76 ± 0.27 | -1.26 ± 0.49 | 0.74 ± 0.26 |
| [F32 3](data/svdF322.json) | 0.872 | -1.73 ± 0.60 | -2.28 ± 0.68 | -2.06 ± 0.52 | -1.25 ± 0.50 | 0.48 ± 0.11 | -0.03 ± 0.27 |
| [C30 1](data/svdC300.json) | 0.532 | 2.23 ± 0.09 | 2.41 ± 0.35 | 2.24 ± 0.09 | 2.17 ± 0.08 | -0.06 ± 0.02 | — |
| [C30 2](data/svdC301.json) | 0.513 | 2.13 ± 1.64 | 1.32 ± 0.56 | 2.14 ± 1.63 | 1.93 ± 1.71 | -0.20 ± 0.26 | — |
| [C30 3](data/svdC302.json) | 0.541 | 1.37 ± 1.06 | 1.35 ± 0.37 | 1.38 ± 1.04 | 1.27 ± 1.09 | -0.09 ± 0.05 | — |
| [C32 1](data/svdC320.json) | 0.6 | 1.59 ± 0.13 | 1.39 ± 0.07 | 1.59 ± 0.13 | 1.63 ± 0.14 | 0.03 ± 0.02 | — |
| [C32 2](data/svdC321.json) | 0.563 | 0.00 ± 0.96 | -0.00 ± 1.09 | 0.00 ± 0.97 | -0.11 ± 0.88 | -0.11 ± 0.14 | — |
| [C32 3](data/svdC322.json) | 0.571 | 0.27 ± 1.18 | -0.22 ± 0.38 | 0.19 ± 0.94 | 0.59 ± 0.85 | 0.31 ± 0.36 | — |
| [S74 1](data/svdS740.json) | 0.948 | 2.37 ± 0.16 | 2.77 ± 0.42 | 2.39 ± 0.16 | 2.30 ± 0.17 | -0.07 ± 0.02 | 2.18 ± 0.16 |
| [S74 2](data/svdS741.json) | 0.881 | -1.39 ± 1.05 | -0.47 ± 1.01 | -0.50 ± 1.01 | 0.18 ± 0.61 | 1.57 ± 0.48 | 0.18 ± 0.61 |
| [S74 3](data/svdS742.json) | 0.826 | 0.01 ± 0.69 | -0.83 ± 1.13 | -0.68 ± 0.97 | 0.74 ± 0.59 | 0.72 ± 0.25 | 0.75 ± 0.54 |
| [S114 1](data/svdS1140.json) | 0.896 | -0.86 ± 0.30 | 1.96 ± 2.06 | 1.81 ± 1.53 | 1.77 ± 0.90 | 2.64 ± 0.84 | — |
| [S114 2](data/svdS1141.json) | 0.885 | 0.82 ± 2.23 | 0.28 ± 2.50 | 0.86 ± 2.47 | 1.05 ± 1.90 | 0.23 ± 0.37 | — |
| [S114 3](data/svdS1142.json) | 0.865 | 2.18 ± 0.62 | 0.20 ± 0.46 | 0.89 ± 0.40 | 0.97 ± 0.53 | -1.21 ± 0.59 | — |
| [B90 1](data/svdB900.json) | 0.863 | 1.00 ± 0.41 | 1.11 ± 0.45 | 1.07 ± 0.43 | 1.01 ± 0.39 | 0.01 ± 0.05 | 0.97 ± 0.36 |
| [B90 2](data/svdB901.json) | 0.829 | 0.02 ± 0.19 | -0.20 ± 0.17 | -0.11 ± 0.16 | 0.12 ± 0.12 | 0.10 ± 0.13 | 0.12 ± 0.10 |
| [B90 3](data/svdB902.json) | 0.858 | -0.93 ± 0.38 | -1.26 ± 0.39 | -1.03 ± 0.39 | 0.02 ± 0.21 | 0.95 ± 0.18 | 0.02 ± 0.21 |
| [X90 1](data/svdX900.json) | 0.846 | 0.51 ± 0.09 | 0.63 ± 0.11 | 0.51 ± 0.09 | 0.50 ± 0.09 | -0.01 ± 0.00 | — |
| [X90 2](data/svdX901.json) | 0.821 | 0.72 ± 0.08 | 0.67 ± 0.11 | 0.72 ± 0.08 | 0.71 ± 0.08 | -0.01 ± 0.01 | — |
| [X90 3](data/svdX902.json) | 0.767 | 0.55 ± 0.15 | 0.62 ± 0.19 | 0.56 ± 0.15 | 0.54 ± 0.14 | -0.02 ± 0.01 | — |

Shrinkage won 14 of 24 point comparisons. Median difference +0.033 µHa/e. The updates share training history. These counts are descriptive.

## Width-one Gaussian transfer

Both dimension-specific source vectors are shown with split scaling. Geometry uses the target metric with the prespecified coefficient. The fitted column uses training energies.

| Cell | Scalar forecast | Scalar fitted | From 74 | From 54 | Geometry | Fitted |
|---|---|---|---|---|---|---|
| [S74](data/transportS74.json) | 0.756 | 0.833 | 1.87 ± 0.34 | 1.51 ± 0.44 | 1.91 ± 0.35 | 1.97 ± 0.38 |
| [S114](data/transportS114.json) | 0.756 | 0.706 | 1.72 ± 0.19 | 0.98 ± 0.48 | 1.73 ± 0.20 | 1.69 ± 0.19 |
| [F32](data/transportF32.json) | 0.781 | 0.847 | 1.95 ± 0.30 | 0.79 ± 0.39 | 1.94 ± 0.30 | 2.01 ± 0.33 |
| [F34](data/transportF34.json) | 0.805 | 0.98 | 1.64 ± 0.49 | 1.21 ± 0.84 | 1.67 ± 0.52 | 1.78 ± 0.64 |
| [S40](data/transportS40.json) | 0.873 | 0.925 | 0.63 ± 0.14 | -0.17 ± 0.25 | 0.59 ± 0.14 | 0.58 ± 0.15 |
| [B75](data/transportB75.json) | 1.195 | 1.547 | 1.72 ± 0.09 | 1.79 ± 0.24 | 1.83 ± 0.22 | 1.74 ± 0.27 |
| [B90](data/transportB90.json) | 1.309 | 1.386 | 1.06 ± 0.29 | 1.39 ± 0.31 | 1.39 ± 0.31 | 1.40 ± 0.33 |
| [B100](data/transportB100.json) | 1.38 | 1.345 | 0.85 ± 0.24 | 1.07 ± 0.18 | 1.07 ± 0.17 | 1.07 ± 0.17 |

## Spin observables at N = 120

The last three columns give the largest absolute split statistic across real and imaginary spin components, the same for charge, and both tests of charge Bragg strength.

| Sample | Spin real | Spin imaginary | Spin splits | Charge splits | Bragg splits |
|---|---|---|---|---|---|
| [sp1010_157100000](data/sp1010_157100000.json) | 0.00045 ± 0.00285 | 0.00143 ± 0.00327 | 0.99 | 1.13 | 1.63 |
| [sp1011_157101000](data/sp1011_157101000.json) | 0.01882 ± 0.00231 | -0.02970 ± 0.00346 | 1.47 | 1.84 | **3.89** |
| [sp2010_157200000](data/sp2010_157200000.json) | 0.00243 ± 0.00413 | -0.00181 ± 0.00529 | 1.24 | 0.92 | 0.31 |
| [sp2011_157201000](data/sp2011_157201000.json) | 0.01724 ± 0.00339 | -0.03540 ± 0.00470 | 1.28 | 1.18 | 0.13 |
| [sp3201_145102000](data/sp3201_145102000.json) | 0.00408 ± 0.00408 | 0.03025 ± 0.00473 | 1.63 | 1.58 | 1.70 |
| [sp3201_146102000](data/sp3201_146102000.json) | 0.00659 ± 0.00427 | 0.02324 ± 0.00490 | 1.63 | 1.24 | 1.05 |
| [sp3210_145100000](data/sp3210_145100000.json) | -0.00004 ± 0.00525 | 0.00195 ± 0.00330 | 1.67 | 1.21 | 1.60 |
| [sp3210_146100000](data/sp3210_146100000.json) | -0.00368 ± 0.00471 | -0.00677 ± 0.00356 | 1.43 | 0.54 | 0.84 |
| [sp3211_145101000](data/sp3211_145101000.json) | 0.02248 ± 0.00441 | -0.04122 ± 0.00382 | 1.60 | **2.39** | **2.52** |
| [sp3211_146101000](data/sp3211_146101000.json) | 0.02358 ± 0.00562 | -0.03923 ± 0.00300 | 1.46 | **2.44** | **2.13** |
