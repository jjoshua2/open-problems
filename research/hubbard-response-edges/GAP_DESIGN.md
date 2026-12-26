# Fresh test of the initial shell energy as a predictor

26 December 2026. The old 84 test labels were already available when the feature was developed. Keep that result exploratory. Before generating any new references, freeze [gap_holdout.py](gap_holdout.py) and these comparisons.

* Train once on the same 81 ladder observations. Predict log error per site after two Krylov steps, using variance per site v and the gain per site d of the complete initial free shell at the parent's Gutzwiller parameter. Use hopping units. The new features are log(v) and log(1+d/v). Fit by ordinary least squares with an intercept.
* Primary comparison against the old model with variance, tie flag and clipped free gap. Report the fraction within a factor two and mean absolute error. Also compare variance alone and the tie flag. A prespecified hybrid uses the new estimate for a tie and the old gap formula otherwise. These are predictions of variational error for this solver, with no guarantee.
* 36 additional combinations of geometry, edge signs, diagonal hopping and occupation, each at U/t = 3, 7 and 13. Keep all 108 observations together and split them by free tie, defined as a gap below 1e−8. Repeated U on one graph is correlated. Save all predictions before computing references. Report misses and numerical residuals. No tuning on the new labels.
