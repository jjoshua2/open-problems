# Joint optimization at rs = 50

The original [issue 12](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/12) reports the 49-parameter state. This directory archives a separate CPU-only experiment on the same HEG2D square 26-electron instance. All local energies are per electron. Lower is better. These are research measurements, with no new leaderboard score.

## What changed

Starting from [bf2](../bf2_frozen.npz), a single stochastic reconfiguration system now includes both the 896 neural Jastrow derivatives and the 54 backflow readout derivatives. The 49 original parameters stayed fixed, for 999 fitted parameters overall. The 104 random feature constants remain fixed. The optimizer retains cross-covariances between the two groups and applies one scale to limit the step. This leaves the wave function family unchanged. The original pair Jastrow slopes are preserved, with no claim of an exact cusp for the full state.

Training used seed 641037, 24 updates of 24 chains × 160 observations, and one fixed average of the last eight post-update states (17–24). The 92,160 training observations do not enter the scores. The maximum discrepancy across 950 log amplitude derivatives on three test configurations was 1.15e-12 or smaller after training. Local energies matched JAX within 7e-16 Ha/electron. The sign, exchange, periodicity and zero readout checks passed.

The [checkpoint](joint.npz) has SHA-256 `2d87c51bf610618c940ff748ccacc09cfc3ef683b0cf83087d2190f7f27adf19`. Its verifier adapter is [state_backflow.py](../state_backflow.py). All subsequent measurements used the same frozen bytes.

## Measurements

The frozen joint model improved on the exact issue 12 state by **2.933 ± 0.291 microhartree per electron** in a two-seed paired comparison. Both seeds favored the new state. A separate direct estimate over 92,160 observations from 120 chains gives **−0.019805179 ± 0.000000583 Ha/electron**. This includes the first, unusually low direct run. The absolute energy uncertainty is larger than the incremental improvement over bf2.

| Reference and sampler | Seeds | Joint minus reference (microhartree/electron) |
|---|---|---:|
| bf2, initial | 371142, 486819 | −0.394 ± 0.129 |
| bf2, replication | 753122, 753123 | −0.483 ± 0.149 |
| bf2, added spin exchanges | 485377, 485378 | −0.453 ± 0.123 |
| bf2, all six runs | All above | −0.443 ± 0.077 |
| Issue 12, original sampler | 913372, 913373 | −2.933 ± 0.291 |

The new sampler proposes an exchange of coordinates between a uniformly chosen up-spin and down-spin electron every eight Gaussian steps. The exchange is its own inverse, so the usual Metropolis density ratio applies. Acceptance was 26.0% and 26.7%. The auxiliary mixture fraction's rank-normalized bulk split R-hat improved from 1.121–1.219 across four standard bf2 runs to 1.005–1.010 with exchanges. The energy difference influence R-hat was below 1.004 in all six. These diagnostics motivated using exchange moves for the combined model. They do not establish complete mixing.

The paired estimator samples the sum of the two unnormalized densities, then evaluates both energies with bounded mixture fractions normalized separately. For the comparison with issue 12, the original arrays were checked for exact numerical equality against the three frozen arrays and both additive readouts set to zero. The amplitude normalization used a separate pilot seed. Each paired seed has 32 independent chains of 512 observations, after 16,000 burn-in steps with 26 steps per stored observation. A separate direct measurement uses only the new state.

Each seed's standard error is the larger of the independent-chain estimate and time-block estimates. Comparisons use equal seed weights. For the aggregate results we also report variation between seeds and take the larger error. The two-seed bootstrap intervals in [confirmation.json](confirmation.json) resample whole chains within each seed. These uncertainty checks cannot exclude bias shared by all chains. The reported weight overlap fractions do not measure serial independence.

## Reproduce

Use the pinned [requirements](../../requirements.txt). From this folder, `python analyze.py` reconstructs the [initial two-seed result](summary.json) and `python confirm.py` reconstructs [all comparisons](confirmation.json) from the raw samples. Python, NumPy and SciPy suffice for those two commands. The following workflow runs record the full fit and evaluation commands.

- [Fit and original evaluation](https://github.com/jjoshua2/open-problems/actions/runs/49416034933)
- [Independent replication and comparison with the issue 12 checkpoint](https://github.com/jjoshua2/open-problems/actions/runs/49417259853)
- [Opposite-spin exchange test](https://github.com/jjoshua2/open-problems/actions/runs/49417412623)

The artifact manifests include the source commits and SHA-256 digests of the downloaded archives. Exact results can vary across machines when retraining. Use the archived checkpoints for comparisons.
