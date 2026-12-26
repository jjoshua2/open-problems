# X-heg2d-dense-18-26-42 checkpoint

2026-12-25 19:55 ET. Claim commit d61267cac4440de16cb8bed16a4774fa163be69c on fork research-index.

## Baselines

The leaderboard JSON for these eight cells lists only projected ph-AFQMC and FN-DMC. The variational targets are our pair-motion entries:

| cell | entry Ha/e | sigma |
|---|---:|---:|
| square_18_P_9_9_0.1 | 40.13027477 | 0.00035364 |
| square_18_P_9_9_0.5 | 0.49264377 | 0.00005408 |
| square_18_P_9_9_1 | -0.25867766 | 0.00002331 |
| square_18_P_9_9_2 | -0.2721684 | 0.00000956 |
| square_26_P_13_13_0.1 | 45.81021284 | 0.00037347 |
| square_26_P_13_13_0.5 | 0.73158593 | 0.00005613 |
| square_42_P_21_21_0.1 | 42.16389836 | 0.00022792 |
| square_42_P_21_21_0.5 | 0.58885944 | 0.00003418 |

No open claim covered these cells before this one. X-dense-2d-gas is done. OVERTAKEN V-130 is the earlier one-round refit.

## Code reused

Pair-motion state and compiled engine from fork/claude/project-thread-g5l0gb qmbl-heg2d-pair-motion, plus the dense checkpoints in research/dense-2d-gas/pair-motion on fork/claude/project-thread-6ifxwq. The newer state.py matches the dense state on the 18-electron rs 0.1 checkpoint to 0 in log|psi|. The compiled engine matches JAX log|psi| to 4e-14. SpinZero log|psi| matches the JAX spin0 path.

## Spin-0 screen, square_18 rs 0.1

c = 1/7, the value stored in the 26-electron rs 10 spin0 checkpoint.

Mixed parent chain, seed 11, 4096 samples, acceptance 0.54:
- parent 40.130830 +/- 0.001646 Ha/e, consistent with the entry 40.130275 +/- 0.000354
- spin-0 reweighted 40.131285 +/- 0.001124 Ha/e
- paired spin minus parent +472 +/- 926 uHa/e

Second mixed chain, seed 3, 2048 samples:
- parent 40.131441 Ha/e
- spin-0 40.131231 Ha/e
- paired difference -210 uHa/e, sample standard deviation of the difference about 75 mHa/e
- <S^2> = -0.00005, std 0.0089

The two seeds do not agree on a gain, and neither resolves the 39 uHa/e linear-response estimate from the 2026-12-25 total-spin log. No crowded-start check and no op_verify yet. square_18 rs 0.5, 1, 2 and the 26 and 42 electron cells are not measured.

## Checkpoint 2026-12-25 20:47 ET, status open

Collected the spin-0 screen (c = 1/7) that the previous run left going. No optimization was repeated. Paired difference = spin-0 local energy minus parent local energy on the same parent samples, block errors over 256-walker blocks. Energies in Ha/e, differences in uHa/e.

| cell | seeds | samples | parent | spin-0 reweighted | paired spin - parent | spin-0 - entry | claimed gain |
|---|---|---:|---:|---:|---:|---:|---:|
| square_18 rs 0.1 | 11 | 4096 | 40.130830(1646) | 40.131285(1124) | +472 +/- 926 | +1011 +/- 1179 | 39 |
| square_18 rs 0.5 | 21, 22 | 24576 | 0.492791(94) | 0.492751(57) | -37 +/- 65 | +107 +/- 79 | 23 |
| square_18 rs 1 | 21 | 8192 | -0.258772(102) | -0.258727(52) | +51 +/- 63 | -49 +/- 57 | 15 |
| square_18 rs 2 | 21 | 8192 | -0.272138(35) | -0.272131(27) | +8 +/- 18 | +38 +/- 29 | 13 |
| square_26 rs 0.1 | 31 | 4096 | 45.810216(1185) | 45.809994(1248) | -85 +/- 747 | -219 +/- 1303 | 197 |
| square_26 rs 0.5 | 31 | 4096 | 0.731366(315) | 0.731507(261) | +169 +/- 154 | -78 +/- 267 | 115 |
| square_42 rs 0.1 | 41 | 1024 | 42.164011(662) | 42.163670(985) | -317 +/- 1500 | -229 +/- 1011 | 63 |
| square_42 rs 0.5 | 41 | 1024 | 0.588905(333) | 0.588815(281) | -91 +/- 120 | -44 +/- 283 | 27 |

The 18 rs 0.5 seeds disagree: seed 21 paired -281 +/- 110, seed 22 +85 +/- 77.

No cell has a spin-0 energy more than 3 combined standard errors below its pair-motion entry, so nothing was packaged, no crowded-start check was run, and op_verify was not run (none was running). Outcome for every cell: inconclusive. The paired spin-minus-parent differences are all within about 1.1 standard errors of zero, and their sample spread is 1.5 to 66 mHa/e, so resolving the claimed 13 to 197 uHa/e gains with this estimator would take roughly 10^2 to 10^3 times more samples. The claimed gains come from the total-spin tool's lower-variance estimate, which this direct local-energy screen neither confirms nor rules out.
