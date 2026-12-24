# Repairing the spin-contaminated 58- and 26-electron pair factors

Research only: no leaderboard entry, no official verifier run, no pull request. Energies are microhartree per electron (uHa/e); errors are one standard error from chain jackknife (reweighting) or chain means (direct VMC).

Correction family (`code/feats.py`): `log|psi_theta| = log|psi_0| + theta.F`, with 12 cusp-preserving features: 4 radial basis sums over parallel pairs (P), 4 over antiparallel pairs (A), and 4 long-wavelength spin plane-wave shells (S).
`code/rw.py` stores, for a bank of |psi_0|^2 samples, the base energy, features and their derivatives, and all up-down swap ratios, so any theta is evaluated afterwards by paired reweighting (`code/rwanal.py`).
`code/con.py` fits on chain half A and evaluates on held-out half B: `Emin` (lowest reweighted energy with ESS >= 0.7), `S2min` (lowest <S^2>^2 with ESS >= 0.7), `Es2zero` (lowest energy with <S^2> = 0 and ESS >= 0.7).

## Swap-index bug

The first `rw.py` indexed flat coordinate arrays by particle number when building swapped configurations. `code/swapfix.py` recomputes the swap ratios and swapped-configuration features with particle indexing and marks the file `swapfix = 1`.
`out/rw_square_58_P_29_29_5_fixed.npz` (written 20:21 ET) has `swapfix = 1`, `done = 1024`. Only the first 448 configurations changed (the ones written by the buggy version); base quantities (l0, E0, G0, F, GF, LF, s0, x) are identical to the unfixed file.
Baseline <S^2> on the fixed file: **1.610 +- 0.129** (chain error), against **1.583 +- 0.115** from the independent `s2_58_5.npz` run. On the 344 configurations shared by the two files the per-configuration values agree to 3.6e-14. The unfixed file gave -12.047.
The energy side never used the swap data, so the Emin theta is identical before and after the fix.

## 58 electrons, rs = 5 (1,024 configurations, fixed file) — `logs/con_58_5_fixed.log`

| fit | split | dE (uHa/e) | <S^2> | base <S^2> | ESS |
|---|---|---:|---:|---:|---:|
| Emin | fit A | -217.5 +- 61.6 | 0.698 +- 0.203 | 1.602 +- 0.197 | 0.70 |
| Emin | held-out B | **-137.2 +- 65.7** | 0.676 +- 0.171 | 1.618 +- 0.171 | 0.71 |
| Emin | all | -176.8 +- 45.0 | 0.687 +- 0.130 | 1.610 +- 0.129 | 0.70 |
| S2min | fit A | -105.0 +- 68.4 | 0.547 +- 0.189 | 1.602 +- 0.197 | 0.70 |
| S2min | held-out B | **-148.3 +- 55.6** | 0.604 +- 0.136 | 1.618 +- 0.171 | 0.73 |
| S2min | all | -126.4 +- 43.8 | 0.575 +- 0.115 | 1.610 +- 0.129 | 0.71 |
| Es2zero | fit A | +711.9 +- 201.0 | 0.132 +- 1.043 | 1.602 +- 0.197 | 0.48 |
| Es2zero | held-out B | +142.0 +- 125.7 | 1.035 +- 0.167 | 1.618 +- 0.171 | 0.56 |
| Es2zero | all | +443.6 +- 128.2 | 0.558 +- 0.555 | 1.610 +- 0.129 | 0.51 |

The S^2 = 0 solve on A failed. Base energy on all configurations: -148960.3 +- 59.8 uHa/e.

Line scan theta = a * theta_fit (`logs/linescan_58_5_fixed.log`), all configurations:

| a | Emin dE | Emin <S^2> | ESS | S2min dE | S2min <S^2> | ESS |
|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | -60.6 +- 11.2 | 1.33 +- 0.12 | 0.98 | -61.6 +- 10.2 | 1.29 +- 0.12 | 0.98 |
| 0.50 | -110.1 +- 22.1 | 1.08 +- 0.12 | 0.92 | -102.5 +- 20.3 | 1.01 +- 0.12 | 0.91 |
| 0.75 | -148.8 +- 33.2 | 0.87 +- 0.13 | 0.82 | -123.8 +- 31.3 | 0.77 +- 0.12 | 0.82 |
| 1.00 | -176.8 +- 45.0 | 0.69 +- 0.13 | 0.70 | -126.4 +- 43.8 | 0.58 +- 0.12 | 0.71 |
| 1.25 | -193.8 +- 57.9 | 0.54 +- 0.14 | 0.58 | -111.6 +- 58.3 | 0.42 +- 0.11 | 0.60 |

Held-out B along the Emin line: -53.6 +- 16.5, -94.3 +- 32.2, -122.2 +- 48.3, -137.2 +- 65.7, -139.2 +- 85.5 at a = 0.25 ... 1.25.
Held-out B along the S2min line: -66.4 +- 13.7, -112.9 +- 26.9, -140.0 +- 40.6, -148.3 +- 55.6, -138.1 +- 72.5.

Weight diagnostics (`logs/wdiag_58_5_fixed.log`): largest weight 0.006 (Emin), 0.004 (S2min), 0.014 (Es2zero); top-5 weight sum 0.024, 0.019, 0.040.
Crowding (`logs/crowdw_58_5_fixed.log`): mean min-nn/rs 0.532 (base), 0.531 (Emin), 0.525 (S2min), 0.533 (Es2zero); weighted P(max count within 1.5 rs >= 5) 0.174, 0.163, 0.176, 0.231. No shift toward crowded configurations for Emin or S2min.

## 58 electrons, rs = 50 (1,024 configurations) — `logs/con_58_50_full.log`

Baseline <S^2> 4.510 +- 0.222. Emin is essentially zero (theta ~ 0).
S2min: all dE +2.2 +- 1.9, <S^2> 2.481 +- 0.190, ESS 0.69; held-out B dE -0.8 +- 2.9, <S^2> 2.644 +- 0.312 (base 4.782 +- 0.329).
Es2zero: all dE +2.8 +- 2.5, <S^2> 2.100 +- 0.183, ESS 0.59; held-out B dE -1.3 +- 4.0, <S^2> 2.211 +- 0.311. S^2 = 0 solve failed.
Weight and crowding checks (`logs/wdiag_58_50_full.log`, `logs/crowdw_58_50_full.log`) show no concentration and no crowding shift.

## 26 electrons, rs = 10 and 20 (earlier, 2,048 configurations)

rs 10: Emin all dE -28.7 +- 25.2 (held-out -26.0 +- 41.0), <S^2> 0.711 vs base 0.219; S2min all dE +205.5 +- 27.9, <S^2> 0.115.
rs 20: Emin all dE -13.9 +- 6.9 (held-out -5.7 +- 10.5), <S^2> 0.616 vs base 0.195; S2min all dE +100.9 +- 14.1, <S^2> 0.161.
Independent baseline <S^2> (2,048 samples): rs 10 0.250 +- 0.026, rs 20 0.167 +- 0.023.

## Direct VMC

`code/vmctheta.py` samples psi_theta directly (checkpointed every record: walkers, log|psi|, RNG key, step, records). It records E, <S^2>, kinetic and potential parts, and crowding.
Two bugs were fixed before the runs used here: the burn-in step update turned the scalar step into a per-chain array, and the <S^2> swaps indexed the flat coordinate array by particle number (same class of bug as above). The fixed <S^2> matches `s2eval.py` exactly on bank configurations.
The runs killed at 20:30-20:32 ET used the buggy <S^2> and are discarded (`out/vmc_s2bug`, not committed).

Checkpoint 21:06 ET, 58e rs = 5, 16 chains, 10 sweeps between records, started from base-state bank configurations after 200 burn-in sweeps (`code/vmcanal.py`):

| run | records | E (uHa/e) | <S^2> | <S^2> median | K/e | V/e | -V/K | min-nn/rs | P(count>=5) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| base | 12/24 | -149171.3 +- 276.3 | 0.435 +- 0.523 | 1.114 | 37727 +- 1495 | -186899 +- 1531 | 4.954 | 0.562 | 0.177 |
| Emin | 11/24 | -149239.9 +- 199.0 | 0.250 +- 0.502 | 0.758 | 38749 +- 1486 | -187989 +- 1434 | 4.851 | 0.552 | 0.199 |

Emin minus base: dE = -68.5 +- 340.5 uHa/e, d<S^2> = -0.184 +- 0.725, dK = +1022 +- 2108, dV = -1091 +- 2098 uHa/e.
This is far too early to confirm or reject the reweighted held-out gain of -137 +- 66 uHa/e. Crowding is unchanged between the two runs.
The 58e rs = 50 direct runs (base and S2min) are queued behind these two (at most two VMC jobs at once, to stay clear of the box memory limit).

## 26 electrons, rs = 50

At 21:06 ET rw.py is at 288/512 configurations and the independent s2.py baseline (512 samples) is still running. Both were restarted from checkpoints after two box-wide OOM group kills (about 20:32 and 20:36 ET). con.py has not been run yet.
