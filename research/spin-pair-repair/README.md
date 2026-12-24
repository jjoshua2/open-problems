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

## Direct VMC (final, 24/24 records each)

`code/vmctheta.py` samples psi_theta directly (checkpointed every record: walkers, log|psi|, RNG key, step, records). It records E, <S^2>, kinetic and potential parts, and crowding.
Two bugs were fixed before the runs used here: the burn-in step update turned the scalar step into a per-chain array, and the <S^2> swaps indexed the flat coordinate array by particle number (same class of bug as above). The fixed <S^2> matches `s2eval.py` exactly on bank configurations.
The runs killed at 20:30-20:32 ET used the buggy <S^2> and are discarded (`out/vmc_s2bug`, not committed).
Settings: 16 chains, 200 burn-in sweeps, 24 records separated by 10 sweeps, seed 3, all runs started from the same base-state bank configurations, so chain b is matched across runs. `code/vmcpaired.py` reports paired (per-chain difference) and unpaired errors. Raw records: `results/vmc/*.npz`; summaries: `results/vmcpaired_*.json`.

| run | E (uHa/e) | <S^2> | <S^2> median | K/e | V/e | min-nn/rs | P(count>=5) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 58e rs 5 base | -149018.1 +- 224.0 | 1.461 +- 0.440 | 1.81 | 37688 +- 1083 | -186706 +- 1130 | 0.545 | 0.216 |
| 58e rs 5 Emin | -149206.7 +- 158.0 | 0.689 +- 0.324 | 0.83 | 38539 +- 1182 | -187746 +- 1143 | 0.546 | 0.190 |
| 58e rs 50 base | -19769.1 +- 7.4 | 4.219 +- 0.752 | 3.58 | 1025 +- 51 | -20794 +- 51 | 0.912 | 0.003 |
| 58e rs 50 S2min | -19778.6 +- 9.2 | 3.705 +- 0.634 | 3.81 | 1074 +- 36 | -20853 +- 36 | 0.939 | 0.042 |

Differences against base (all 24 records):

| comparison | dE paired | dE unpaired | d<S^2> paired | d<S^2> unpaired |
|---|---:|---:|---:|---:|
| 58e rs 5, Emin - base | -188.6 +- 292.3 | -188.6 +- 274.1 | -0.772 +- 0.462 | -0.772 +- 0.547 |
| 58e rs 50, S2min - base | -9.5 +- 10.3 | -9.5 +- 11.8 | -0.514 +- 1.055 | -0.514 +- 0.983 |

Pairing gave no variance reduction (chain correlation of E is -0.15 at rs 5 and +0.25 at rs 50). All records are finite.

Equilibration / drift (record means split into halves; quarters for <S^2>):

| run | E rec 1-12 | E rec 13-24 | <S^2> quarters |
|---|---:|---:|---|
| 58e rs 5 base | -149171.3 | -148864.8 | 0.22, 0.65, 2.07, 2.90 |
| 58e rs 5 Emin | -149259.0 | -149154.5 | 0.54, -0.05, 0.89, 1.38 |
| 58e rs 50 base | -19782.5 | -19755.7 | 4.90, 3.25, 3.76, 4.96 |
| 58e rs 50 S2min | -19766.7 | -19790.4 | 3.27, 4.02, 3.59, 3.94 |

- 58e rs 5: <S^2> drifts upward through the run in both states (base 0.43 -> 2.49 between halves), so the <S^2> level is not equilibrated after the 200-sweep burn-in; the paired drop -0.77 +- 0.46 is only 1.7 sigma. The energy difference is far too noisy (+-290 uHa/e) to confirm or reject the reweighted held-out gain of -137 +- 66 uHa/e; it is consistent with it and with zero. By thirds, paired dE is +235 +- 350, -714 +- 510, -87 +- 541.
- 58e rs 50: the two runs drift in opposite directions in energy (per-chain slope +1.9 +- 0.8 uHa/e per record for base, -1.7 +- 1.5 for S2min). Paired dE by thirds: +26.2 +- 20.0, -19.1 +- 13.7, -35.5 +- 15.8; second half -34.7 +- 14.4. The all-record -9.5 +- 10.3 is therefore window dependent, and the run is too short to separate drift from a real shift. The direct <S^2> drop (-0.51 +- 1.06) is smaller than the reweighted one (about -2.0) and not significant. Direct crowding: P(count within 1.5 rs >= 5) is 0.042 for S2min vs 0.003 for base, from 4 chains vs 1 chain, a mild increase; the reweighted crowding check showed no shift.

## 26 electrons, rs = 50 (final, 512 configurations)

`out/rw_square_26_P_13_13_50.npz`: done = 512, all arrays finite, 32 chains, all 169 up-down swaps. The run started at 19:50 ET with the fixed `rw.py` (last modified 18:12 ET) and resumed from 192 after restarts. Swap-index check (`code/swapcheck_small.py`, 8 random configurations including 2 from the first 192): stored swap <S^2> equals the particle-indexed recomputation to 1.2e-13 and differs from the flat-indexed one by up to 3.8, so the stored swaps are correct.
Baseline <S^2> from stored swaps: 3.686 +- 0.307 (chain error; 0.196 sample error), median 4.315. The independent `s2.py` run (512 draws with replacement from the 32 bank chains) gave 3.23 +- 0.20, median 3.82; the 0.46 difference is about 1.2 combined sigma and consistent with sampling noise. This state is strongly spin contaminated, unlike 26e rs 10 and 20 (about 0.2).

`con.py` (`logs/con_square_26_P_13_13_50.log`, `results/con_square_26_P_13_13_50.json`), base energy -19822.5 +- 3.0 uHa/e:

| fit | split | dE (uHa/e) | <S^2> | base <S^2> | ESS |
|---|---|---:|---:|---:|---:|
| Emin | fit A | -4.6 +- 2.6 | 5.095 +- 0.527 | 3.451 +- 0.506 | 0.70 |
| Emin | held-out B | +1.0 +- 2.7 | 5.097 +- 0.362 | 3.920 +- 0.355 | 0.66 |
| Emin | all | -1.5 +- 1.9 | 5.096 +- 0.304 | 3.686 +- 0.307 | 0.68 |
| S2min | fit A | +6.4 +- 4.2 | 1.833 +- 0.485 | 3.451 +- 0.506 | 0.70 |
| S2min | held-out B | +7.0 +- 3.2 | 2.537 +- 0.457 | 3.920 +- 0.355 | 0.70 |
| S2min | all | +6.5 +- 2.6 | 2.170 +- 0.335 | 3.686 +- 0.307 | 0.70 |
| Es2zero | fit A | +9.8 +- 5.9 | 1.362 +- 0.455 | 3.451 +- 0.506 | 0.54 |
| Es2zero | held-out B | +9.6 +- 4.0 | 2.018 +- 0.499 | 3.920 +- 0.355 | 0.53 |
| Es2zero | all | +9.6 +- 3.6 | 1.671 +- 0.335 | 3.686 +- 0.307 | 0.54 |

The S^2 = 0 solve on A failed. The Emin fit raises <S^2> (3.69 -> 5.10) for no held-out energy gain; lowering <S^2> costs energy (+6.5 +- 2.6 for S2min, +9.6 +- 3.6 for Es2zero).

Line scan theta = a * theta_fit (`logs/linescan_26_50.log`), all configurations: Emin dE -0.9, -1.5, -1.7, -1.5, -0.7 at a = 0.25 ... 1.25 with <S^2> 4.03, 4.38, 4.74, 5.10, 5.46; S2min dE +1.1, +2.6, +4.4, +6.5, +9.0 with <S^2> 3.29, 2.90, 2.52, 2.17, 1.84.

Weights (`logs/wdiag_26_50.log`): largest weight 0.010 (Emin), 0.008 (S2min), 0.012 (Es2zero); top-5 sums 0.046, 0.034, 0.047. No concentration.
Crowding (`logs/crowdw_26_50.log`): mean min-nn/rs 1.029 (base), 1.031 (Emin), 1.025 (S2min), 1.026 (Es2zero); weighted P(max count >= 4) 0.229, 0.222, 0.239, 0.241. No crowding shift.

## Conclusion

Refitting the 12-term spin-dependent pair factor lowers <S^2> on every state, but only partly (never to 0 within the ESS >= 0.7 trust region; the <S^2> = 0 fits failed or broke the ESS floor).
An energy gain appears only for 58e rs 5 in reweighting (held-out -137 +- 66 uHa/e for Emin, -148 +- 56 for S2min); direct VMC gives -189 +- 292 (paired), inconclusive, with <S^2> not equilibrated.
At 58e rs 50 and 26e rs 50 lowering <S^2> costs nothing measurable or a few uHa/e, and Emin finds no gain. At 26e rs 10 and 20, Emin gains are small and consistent with zero on held-out data while raising <S^2>.
No repaired state was scored with the official verifier, and nothing was submitted.
