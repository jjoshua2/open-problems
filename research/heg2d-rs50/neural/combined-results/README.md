# Combining angular correlations and joint optimization

For HEG2D/square_26_P_13_13_50, the frozen [combined state](combined.npz) uses the seven arrays in [joint.npz](../joint-results/joint.npz) plus the 21 theta values from [angular.npz](../angular-results/angular.npz). It has 1,020 fitted parameters in total. No further fitting or scaling followed either experiment. The angular factor is positive and keeps the joint model's nodes. The angular coefficients were originally fitted on bf2. The incremental comparison here tests whether they transfer to the jointly optimized state.

The checkpoint was fixed in [a371079](https://github.com/jjoshua2/open-problems/commit/a37107928b3a874397a4313e363c91f4384a599c) before the six [measurement jobs](https://github.com/jjoshua2/open-problems/actions/runs/49417902300). All jobs checked the source arrays and checkpoint digest. The complete analytic energy agreed with the JAX Hessian on three test configurations to within 1.37e-14 Ha/electron. See [derivative checks](combined-check.json).

## Results

The primary comparison with the original 49-parameter [issue 12 state](../../final_state.npz) gives **−3.091 ± 0.359 microhartree per electron**. On top of the jointly optimized network the angular term contributed **−0.442 ± 0.101 microhartree per electron**. Each row below comes from fresh simulations. The individual gains are not added together.

| Paired comparison | First seed | Second seed | 95% chain bootstrap interval for mean |
|---|---:|---:|---:|
| Combined minus issue 12 | −3.450 | −2.732 | [−3.569, −2.597] |
| Combined minus joint | −0.517 | −0.368 | [−0.616, −0.262] |

All entries are microhartree per electron. Because both wave functions are measured on the same configurations, correlated energy fluctuations cancel in the difference. The paired comparisons were the main tests of incremental improvement. Bulk split R-hat was at most 1.0023 for their energy difference influence functions. The auxiliary mixture fractions still reached 1.0165. Weight overlap was at least 98.5%.

### Absolute energy cross-check

The first independent absolute measurements ranked the two states in the opposite order, with combined minus joint at +2.256 ± 0.999 microhartree per electron. This is about 2.7 combined standard errors away from the paired result. The original joint measurements used Gaussian proposals alone. The combined state used additional opposite-spin exchanges. This difference in settings and ordinary Monte Carlo noise both complicate interpretation.

A [matched follow-up](https://github.com/jjoshua2/open-problems/actions/runs/49418468751) used the same exchange sampler, 48 chains, 1,024 observations per chain, 16,000 burn-in steps and thinning by 26 for both states. Independent seeds 271201–02 set theta to zero to recover joint exactly. Seeds 271203–04 used the frozen combined values. No weights were tuned during this check.

| Independent direct runs | Joint (Ha/electron) | Combined (Ha/electron) | Combined minus joint (microhartree/electron) |
|---|---:|---:|---:|
| Initial | −0.019805179 ± 0.000000583 | −0.019802923 ± 0.000000811 | +2.256 ± 0.999 |
| Matched | −0.019803732 ± 0.000000456 | −0.019803769 ± 0.000000506 | −0.037 ± 0.682 |
| All direct | −0.019804432 ± 0.000000435 | −0.019803444 ± 0.000000385 | +0.988 ± 0.581 |

With 98,304 observations per state, the matched comparison cannot distinguish the two energies. It agrees with the paired comparison within 0.59 combined standard errors. The pooled contrast is still 2.43 standard errors from the paired estimate and favors joint in its central value. Both checkpoints improve on the original in paired tests. Treat the incremental angular gain as provisional and keep both checkpoints. A higher-precision independent comparison with a common sampler would help resolve it.

These cross-checks use independent chains for each state and exclude the paired samples. The pooled direct line weights every retained observation equally, keeping all nine direct runs. It is a descriptive estimate because the decision to add runs followed inspection of the initial estimates. See [matched.json](matched.json) and run `python matched.py` to reproduce it.

### Sampling and uncertainty

Each of the six initial CPU jobs used an independent seed and a Metropolis proposal to exchange opposite-spin coordinates every eight Gaussian moves. Each chain had 16,000 burn-in steps and 26 steps between recorded observations. For each reference, two 32 × 512 paired measurements used a mixture of the two densities. For the absolute energy, two independent 40 × 768 measurements sampled only the frozen candidate. There was no clipping or selection of individual measurements.

The initial and matched comparisons use equal seed weights. Error bars use the larger of propagated error and empirical between-seed standard error. The propagated error starts with the larger of chain and block estimates within each seed. Two seeds alone give a noisy estimate of between-seed variation. Whole-chain bootstrap intervals and split R-hat diagnostics are in [summary.json](summary.json). An interval accounts for observed sampling variability and cannot rule out an unsampled mode.

## Reproduction

From this folder, run `python validate.py` to rebuild the summary from the saved arrays. To run from scratch, install the [pinned dependencies](../../requirements.txt), change to the parent neural directory, then run `python check_angular.py --combined` and `python combined.py SEED` for seeds 170812 through 170817 inclusive. Seeds 170812–13 compare with joint, 170814–15 compare with the original issue 12 state and 170816–17 estimate absolute energy. The [adapter](../state_angular.py) accepts all eight arrays in the checkpoint. The checkpoint SHA-256 digest is `a0b1bf33f0b049824dd4ea8e73de718b4044a2156d598925d04bd7fc83a24ac1`.

These are local VMC estimates. The upstream issue and historical scores remain unchanged.
