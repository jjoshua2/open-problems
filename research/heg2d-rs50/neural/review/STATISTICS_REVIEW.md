# Independent statistical review

Reviewed the saved arrays and scorecards from the completed GitHub Actions runs; no new Monte Carlo sampling was performed. Backflow source revision: `685b1dc3422351e9e7f32d1f2fe10f9f5c8bec30`. Refinement run: `49391063228`, artifact `16808813478`. Neural verification run: `49389132411`, artifacts `16809676014` and `16807784466`.

## Backflow bridge comparison

The 48 independent chains contain 768 retained samples each. Recomputing the two self-normalized ratios reproduces candidate minus neural reference **-1.0851653848 microhartree/electron**. The reported conservative SEM is **0.1833676066 microhartree/electron**, or a 5.92 SEM separation. This SEM is the maximum of independent-chain and several blocking estimates.

Deleting each whole chain in turn and recomputing both ratios gives a jackknife SEM of **0.1378223206 microhartree/electron**. The estimated finite-sample ratio bias is **+0.0011948444 microhartree/electron**, less than 1% of the reported SEM. Bias correction gives -1.0863602292 microhartree/electron. A reproducible 20,000-replicate whole-chain bootstrap (resampling seed 194057) gives SEM 0.1364592041 and percentile 95% interval **[-1.363993, -0.830342] microhartree/electron**. These checks preserve the observed within-chain correlation.

All leave-one-chain-out deltas remain negative, from -1.119558 to -1.020015 microhartree/electron. The largest deletion shift is 0.355 of the reported SEM. The first- and second-half deltas are -1.144676 and -1.029648 microhartree/electron; their difference is 0.35 independent-chain SEM. The improvement is not driven by one chain or an obvious first-to-second-half trend.

The weight ESS fractions, 0.997359 and 0.995430, measure overlap only. They are not serial-correlation-adjusted effective sample sizes. The variance of the difference influence function and the reported SEM imply approximately 12,951 effective observations for that particular difference, versus 36,864 retained configurations; this is only a variance-equivalent diagnostic, not an official ESS calculation.

### Mixing qualification

Custom rank-normalized split R-hat is approximately 1.0037 for the difference influence function and at most 1.00495 for either local energy. The mixture fraction itself has bulk R-hat **1.05966**, indicating slower mixing in that auxiliary observable. These custom audit diagnostics are not official verifier gates. Its first-to-second-half shift is -0.0020972 +/- 0.0020132, or 1.04 SEM. The ratio jackknife and energy diagnostics are reassuring, but they cannot exclude an unvisited mode or shared equilibration bias. The bridge result should therefore remain an experimental comparison until the independent official sampling checks complete.

For a tail sensitivity diagnostic only, deleting the single largest absolute influence shifts the delta by +0.07836 microhartree/electron; deleting the largest 0.1% shifts it by +0.17674 microhartree/electron. The production estimate remains untrimmed. This does not reveal a single-event explanation of the observed improvement.

The independently sampled direct backflow energy is **-0.0198031778290 +/- 0.0000007816290 Ha/electron**. It agrees with the bridge candidate energy within 0.243 combined SEM. Its difference from the neural official combined mean is only 0.728 combined SEM, so direct absolute measurements alone do not yet resolve the small backflow improvement.

## Neural official verification

Both scorecards have `qualified: true`, `status: warn`, and all physics gates pass. Seed 981265 gives -0.019801919345588562 +/- 6.865588906784743e-7 Ha/electron. Seed 981266 gives -0.019803108151599334 +/- 6.945614305233565e-7 Ha/electron.

The inverse-variance combined estimate is **-0.01980250686060024 +/- 4.88275182185293e-7 Ha/electron**. The two seeds differ by 1.21727 combined SEM. This is 0.72998047% lower than the listed -0.019659 Ha/electron VMC reference. Relative to the earlier 49-parameter official combined result, the improvement is **2.49500995 +/- 0.68241211 microhartree/electron**, or 3.65616 SEM.

Retain the warnings in any report: seed 981265 has maximum R-hat 1.0249 and Hill tail index 2.64; seed 981266 has maximum R-hat 1.0171. These are qualifying entrant-side executions of the public verifier, not maintainer acceptance or an exact-ground-state claim.

## Conclusion

The saved data support proceeding with independent official evaluation of the frozen refined backflow checkpoint. The conservative reported bridge uncertainty is larger than both independent-chain jackknife and bootstrap estimates, and ratio-estimator bias is negligible at the present precision. Preserve the auxiliary weight-mixing caveat and the distinction between paired sensitivity and absolute-energy resolution.

Machine-readable calculations are in `statistics-review.json`. The accompanying `audit_statistics.py` accepts the saved bridge array, original bridge/direct JSON reports, and two neural scorecards as CLI inputs. With its default bootstrap seed 194057 and 20,000 resamples, it exactly reproduces the complete numerical JSON object. It does not generate new Monte Carlo samples. See its `--help` output for the command and path arguments.
