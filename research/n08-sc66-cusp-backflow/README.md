# X-n08-3d66-cusp-backflow: zero like-spin backflow slope at sc_66, rs 1 and rs 5

Research only. Prepared by an AI system (Grok Bot), not checked by a person. Branch hubbard-x-n08-3d66-cusp-backflow-20261224.

## States
- rs 1: entry HEG3D/sc_66_P_33_33_1, branch qmbl-heg3d-sc66-sjb, params sha256 bb90f176...d1e7 (states/rs1_params.npz), state.py states/rs1_state.py.
- rs 5: entry HEG3D/sc_66_P_33_33_5, commit b0a32c04 research/heg3d-sc66/submission-sc66b5, params sha256 7f77725c...ad7d (states/rs5_params.npz). Its c3 (three-body) coefficients are all zero, so it is plain SJB.
- Both use eta(r) = (r - Lc)^3 sum_{l=0..7} a_l r^l, Lc = L/2, with all 8 eta coefficients free. So the constraint eta_par'(0) = 0 is a1 = 3 a0 / Lc = 6 a0 / L, as on the library page.

## Slope checks (results_slope_eta.json, contact_slope_rs{1,5}.out)
| rs | eta_par'(0) analytic | finite difference | after projection, FD | added like-spin slope 2 eta'(0)/(1+2 eta(0)) | / 0.25 |
|---|---|---|---|---|---|
| 1 | 0.01000911 | 0.01000911 | -1.2e-12 | +0.01819 | +0.073 |
| 5 | 0.03487559 | 0.03487559 | -9.3e-14 | +0.07185 | +0.287 |

Forced like-spin contact probe of log|psi| (both electrons moved symmetrically, directions averaged, Richardson extrapolation; same method as true_cusp.py):
| rs | baseline median slope (target 0.25) | projected median slope |
|---|---|---|
| 1 (16 stored entry configs, 4896 probes) | 0.26804 (10-90%: 0.2647 to 0.2696) | 0.24999993 |
| 5 (6 uniform random configs, 1836 probes) | 0.32120 (10-90%: 0.2703 to 0.3507) | 0.24999986 |

So the projection removes the slope error exactly. The error of these two entries is +7% and +29% of the correct slope, not larger than the correct slope (the "13 of 16 cells" statement refers to patunz's published base parameters).

Projection (minimal Euclidean, library page): rs 1 eta_par (a0, a1) (-0.00145430, -0.00162909) -> (-0.00159863, -0.00147238); rs 5 (3.3809e-6, -7.4508e-6) -> (1.9425e-6, 3.5782e-7).

## Paired energies, rs 1 (results_paired.json)
VMC: 32 chains, single-electron Metropolis, 45 warm-up sweeps, blocks of 4 sweeps, uniform and compressed (central cube, side 0.5 L) starts, for baseline and projection. Runs were killed by a box-wide OOM event at blocks 10-13. Energies on 96 subsampled configurations per run (blocks >= 2), local kinetic energy by Hessian-vector products of reverse-mode gradients (no fwdlap, no dense Hessian), Ewald from the verifier.

| samples from | start | E of sampled state (uHa/e) | paired local diff proj - base (uHa/e) | reweighted diff | ESS frac |
|---|---|---|---|---|---|
| base | compressed | 573543 +- 896 | -299 +- 99 | -326 | 0.9998 |
| base | uniform | 572837 +- 1058 | -204 +- 138 | -177 | 0.9998 |
| proj | compressed | 571137 +- 815 | +228 +- 110 | (base - proj) -220 | 0.9999 |
| proj | uniform | 573184 +- 1136 | -15 +- 117 | (base - proj) +11 | 0.9999 |

Combined (each state from its own direct runs plus reweighted estimates from the other state's runs): E_base 572476 +- 480, E_proj 572389 +- 478, proj - base = **-87 +- 678 uHa/e**.
Direct only: proj - base = -1416 +- 952 uHa/e, but the proj compressed start is 2 mHa/e below proj uniform, so the starts have not mixed well.
Entry value 572036 +- 184 uHa/e (4096 samples).

Checks: log|psi| split R-hat 1.046 to 1.061 over all blocks, 1.074 to 1.128 on second halves (results_rhat_logpsi.json); acceptance 0.52 to 0.59. Kinetic balance (mean T_lap - mean T_grad) is between -130 and +137 mHa/e with SE 60 to 130 mHa/e, so not resolved at this sample size. Min nearest-neighbour distance: minimum 0.051 to 0.096 bohr, median 0.36 to 0.39 bohr; no crowding seen (no three-body term).

## rs 5
Slope checks done (above). VMC runs reached only block 1 before the OOM event; energies not evaluated. Constrained refit (refit.py) not run.

## Outcome
Slope constraint verified exactly at both rs. rs 1 energy: projection changes the energy by -87 +- 678 uHa/e, consistent with zero and with Q-14 (no cost at 114e). Not resolved: error bar is large, starts disagree, refit missing. rs 5 energy unresolved.

## Continuation 2026-12-24 03:14-03:58 ET (sequential, one sc_66 process at a time)
VMC resumed from runs/*/ckpt.pkl with seq_vmc.sh (round robin, one process at a time, nice 19, single thread). rs 5 now has 17 blocks (base uniform, base compressed, proj uniform) and 24 blocks (proj compressed).
log|psi| cross-start split R-hat (uniform + compressed chains together, rhat_cross.py): rs 5 base 1.041 (all blocks), 1.052 dropping blocks < 4; rs 5 proj 1.048 (all), 1.077 dropping blocks < 4. Mean radius from the centre cross-start R-hat 1.048 and 1.041.

rs 5 energies so far: only the two BASELINE-sampled runs evaluated (quick_multi.py, 256 configs per run, blocks >= 2, chunk 2 to keep memory near 2 GB; chunk 16 reached 12 GB RSS and was killed by hand).
| run | paired local proj - base (uHa/e) | reweighted proj - base (uHa/e) | ESS frac |
|---|---|---|---|
| base compressed | -767 +- 199 (median -554) | +827 +- 168 | 0.542 |
| base uniform | -709 +- 155 (median -433) | +906 +- 170 | 0.526 |
Baseline energy -76274 +- 143 uHa/e. The paired local difference and the reweighted difference have opposite signs: the local difference has heavy tails (outliers to -16 mHa/e, one projected |T_lap - T_grad| of 1.6e7 uHa/e), and the outliers carry tiny reweighting weights, so they sit where the projection is small. The projected-sampled runs are needed to decide; quick_multi.py 5 was still evaluating them at wrap-up.
Kinetic balance (uHa/e): base +2334 +- 2252 and +5828 +- 1750; proj on base samples is dominated by outliers.
Crowding: min nearest-neighbour distance 0.735 to 0.749 bohr, median 2.5 to 2.6 bohr; none.
rs 1 not extended; constrained refit (refit.py) not run.

## Continuation 2026-12-24 03:59-04:45 ET (finish)
All four rs 5 runs evaluated (quick_multi.py 5 256 2 base,proj, CHUNK=2, 256 configs per run, blocks >= 2). analyze_multi.py 5 -> results_multi_rs5.json.

| rs 5 run (sampled state) | E sampled state (uHa/e) | paired local proj - base | reweighted E of the other state | ESS frac |
|---|---|---|---|---|
| base compressed | -76243.1 +- 202.1 | -767.5 +- 199.3 | proj -75023.9 | 0.542 |
| base uniform | -76304.9 +- 203.0 | -709.0 +- 155.6 | proj -75266.7 | 0.526 |
| proj compressed | proj -75579.4 +- 219.2 | +791.6 +- 125.3 | base -76382.3 | 0.462 |
| proj uniform | proj -75443.7 +- 246.4 | +827.0 +- 118.5 | base -76828.3 | 0.309 |

Direct: E_base -76274.0 (starts -76243.1, -76304.9), E_proj -75511.6 (starts -75579.4, -75443.7); proj - base = **+754.3 +- 217.6 uHa/e**.
Bidirectional combined (direct + reweighted): E_base -76370.7 +- 117.7, E_proj -75398.9 +- 134.8; proj - base = **+971.7 +- 178.9 uHa/e**.
The paired local difference flips sign with the sampling distribution (negative on baseline samples, positive on projection samples) because of heavy tails; direct sampling and reweighting in both directions agree that the raw projection is higher (worse) by ~0.75-1.0 mHa/e.

Constrained refit (refit.py, constraint a1 = 6 a0 / L kept at <= 1e-22, 128 configs from baseline uniform blocks, SR in the constrained subspace):
- step limit 2e-6 (results_refit_rs5.json, refit_small/): 6 steps moved parameters by <= 1.2e-5; reweighted refit - base +746.6 -> +745.0 uHa/e (no progress).
- step limit 3e-4 (refit_big.py, results_refit_rs5_big.json): reweighted refit - base on training configs +746.6 (step 0 = projection) -> +706.5, +666.3, +625.8, +585.0, +543.9, +502.3, +460.3, +417.7 (step 8); ESS frac 0.53 -> 0.62. Stopped at step 8 for time; still decreasing, not converged.
- Independent check on the projection-sampled runs (eval_extra.py, refit_eval_rs5.py -> results_refit_eval_rs5.json), params/rs5_refit.npz = step 8, params/rs5_refit4.npz = step 4:

| proj-sampled run | direct E refit step 8 | paired refit8 - base | paired refit8 - proj | reweighted E refit8 (ESS frac) | paired refit4 - base |
|---|---|---|---|---|---|
| proj compressed | -75665.1 +- 196.3 | +706.0 +- 108.1 | -85.6 +- 40.5 | -75941.2 +- 216.5 (0.963) | +766.7 +- 115.5 |
| proj uniform | -75518.4 +- 214.2 | +752.4 +- 96.0 | -74.6 +- 49.1 | -75954.7 +- 223.4 (0.950) | +807.0 +- 105.1 |

So the constrained refit recovers ~80 uHa/e of the ~0.75-0.8 mHa/e loss of the raw projection but stays ~730 uHa/e above the baseline on the projection-sampled runs.

Kinetic balance (mean T_lap - T_grad, uHa/e): rs 5 baseline +2334 +- 2252, +5828 +- 1750 on its own samples; projection +6466 +- 1750, +3146 +- 2667 on its own samples; projection on baseline samples is outlier dominated (-75896 +- 64723). Medians are positive for all states. Not a resolved mismatch.
R-hat: rs 5 cross-start log|psi| split R-hat base 1.041, proj 1.048 (all blocks); energy R-hat within runs 0.97-1.03.
Crowding: min nearest-neighbour distance 0.47-0.75 bohr, median 2.5-2.6 bohr; none.
rs 1 not extended (unchanged: proj - base -87 +- 678 uHa/e).

## Final outcome
rs 5: the exact like-spin cusp constraint (raw projection) raises the energy by +754 +- 218 uHa/e (direct) and +972 +- 179 uHa/e (bidirectional); the constrained refit (8 SR steps, not converged) is still ~+730 uHa/e above baseline. Outcome: mixed (constraint costs energy at rs 5 at the tested refit depth; rs 1 inconclusive; refit not run to convergence).
