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
