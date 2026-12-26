# Where long-chain energy differences come from

**Prioritize the size of the scored state at small spacing.** On the 102-atom STO-6G chain at 1 bohr, moving from 90 multiplets to the largest archived DMRG run lowers the deterministic energy by 10.297 µHa/atom. The measured energy differs from the deterministic value for the *same* 90-multiplet state by only +0.767 µHa/atom. At 2.8 bohr the corresponding compression difference is just 0.333. A first experiment would increase the 90-multiplet budget at 1 bohr, comparing deterministic energy recovered per added unit of verifier time and checking whether the larger state still fits.

## Predict long chains without fitting them

Use e(N) = a + b/N + c/N² at each spacing separately, as in the [record book](https://github.com/jjoshua2/open-problems/blob/c4527716007fe21ba16a38cf03dd0da715d7dd49/research/record-book/hlaw.py). Evaluate at 70 and 102 **before** any clipping to a measured energy. Compare with the largest archived DMRG run. The four spacings are shared across the two lengths, so these are eight related comparisons. Both outcomes were already public within the project. The regression excludes them, but method selection is retrospective.

| Inputs to the fit | Mean absolute error | RMS error | Largest absolute error |
|---|---:|---:|---:|
| 30, 50 linear in 1/N | 12.231 | 14.813 | 29.371 |
| 10, 30, 50 quadratic (existing rule) | 0.914 | 1.342 | 3.241 |
| 22, 30, 50 quadratic | 0.817 | 1.112 | 2.428 |
| Equal mean of the two quadratics | 0.531 | 0.645 | 1.135 |
| Weight fitted on other three spacings | 0.882 | 1.148 | 2.343 |

All errors in µHa/atom. The 22-atom version beats the linear baseline on all eight, but loses to the 10-atom version at both lengths at R=1.4. All eight of its predictions are more negative than the large DMRG reference. The equal mean was motivated by seeing that bias and partially opposing residuals. It needs new lengths or spacings for prospective validation. Fitting a single weight by least squares on the other three spacings gives unstable weights on the 22-atom rule (0.191–0.705). There is no clear case for learning more parameters here.

## Separate the differences

| N | R in bohr | Large DMRG − 22-based fit | Compact − large DMRG | Sample − compact DMRG | Last difference / quoted SE |
|---:|---:|---:|---:|---:|---:|
| 70 | 1 | +0.722 | 5.363 | +3.110 | +1.92 |
| 70 | 1.4 | +0.917 | 1.500 | −0.041 | −0.06 |
| 70 | 1.8 | +0.278 | 2.197 | −0.374 | −0.67 |
| 70 | 2.8 | +0.045 | 0.195 | +0.198 | +1.11 |
| 102 | 1 | +1.459 | 10.297 | +0.767 | +0.38 |
| 102 | 1.4 | +2.428 | 2.829 | +0.495 | +0.59 |
| 102 | 1.8 | +0.649 | 3.534 | +0.719 | +0.99 |
| 102 | 2.8 | +0.036 | 0.333 | −0.048 | −0.22 |

The three signed energy columns add to sample minus fit, within rounding. Mean compression difference is **3.281** versus **0.719** mean absolute sampling difference. The largest DMRG run is itself a variational approximation. Its difference from a fit cannot identify its residual error to the ground state. All eight archived accelerated measurements had tail warnings and some had mixing warnings. The z values are descriptive. They cannot certify a sampler. The projected AFQMC reference at N=102, R=1.4 sits 364.143 µHa/atom below the 22-based prediction. This corroborates the earlier flag for source review and supplies no basis for silently replacing that datum.

## Reproduce

Run `node holdout.js > replay.csv` and `diff -u residuals.csv replay.csv` in this directory. Run `node check.js` for a second calculation using divided differences, the signed decomposition checks and the summary statistics. No external packages. [Inputs](inputs.csv) use Ha/atom. [Outputs](residuals.csv) use µHa/atom for differences, Ha/atom for pred_Ha, dimensionless weights and z scores. old and new denote the 10- and 22-atom rules. loo excludes the entire target spacing, both lengths together, from estimating the mixture weight.

- [Catalogue blobs](sources.csv) at [QMBL](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/Hchain) give the lowest printed FCI/DMRG/LDMRG total divided by N at 10, 30 and 50. At 50 this selects LDMRG. The old rule takes the lowest printed value even when less precise, as at N=10, R=1.8. Rounding matters on this scale. Long-chain ph-AFQMC totals are separate diagnostics.
- [O-43](../../log/2026-12-24-O-43-CLAUDE.md) supplies the deterministic 22-atom column. The [long-chain log](../../log/2026-12-24-X-hchain-mps-long-Claude.md) supplies both deterministic columns for 70 and 102. [Entries 391–398](../../data/entries.csv) and [our results](../../data/our-results.csv) supply sampled means and uncertainties. Use these standard errors in Ha/atom. The initial record-book queue understated them by about 100×.
- Checks rejected a missing row, duplicate cell, zero uncertainty and inconsistent training data. Changing a held-out energy leaves its quadratic prediction unchanged. This analysis makes no new verifier measurement or leaderboard claim.

## Prospective follow-up

[The 102-atom test](../hchain-102-multiplets/README.md) improved on K121 by 4.575 µHa/atom with 200 multiplets and one final tight sweep. The original holdout and compression targets above stay frozen. The new checkpoint is a research state without a verifier score.
