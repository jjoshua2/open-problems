# O-10 width law test (Muse)

Locked law w = c(rs)*sqrt(rs) bohr, c(rs) = (rs/15)^(3/4), before sampling.
Fresh draws seed 2026122401, 24 chains x 80, 21P rs15 and rs40, both outer
families (reciprocal, spectral) on same draws, paired reweighted estimator
identical to radial_fix.py / O-10. Widths: law/sqrt(2), law, law*sqrt(2),
quarter-rs control. Scripts: fresh.py, eval.py (run in HEG2D-mixed with
env.sh, qmbl-2140 venv). Results: result_21_P_21_0_15.json,
result_21_P_21_0_40.json.

Savings (uHa/e, mean +- SE):

| cell | family | law/sqrt2 | law | law*sqrt2 | quarter rs |
|---|---|---:|---:|---:|---:|
| 21P rs15 | reciprocal | -0.096+-0.405 | 2.439+-0.678 | 3.724+-1.471 | 2.076+-0.645 |
| 21P rs15 | spectral | -0.064+-0.424 | 2.539+-0.682 | -1.349+-1.496 | 2.225+-0.644 |
| 21P rs40 | reciprocal | 0.176+-0.030 | 1.891+-0.184 | 0.140+-0.868 | 0.312+-0.048 |
| 21P rs40 | spectral | 0.189+-0.035 | 0.233+-0.185 | -15.009+-1.050 | 0.287+-0.050 |

Reading: law clears >2SE in 3 of 4 family/density cells; spectral rs40 is
positive but inside the gate (1.3 SE) -- inconclusive (Muse), not failed.
Reciprocal wants the wider law width at rs40 (law beats quarter by
1.579+-0.164 paired); spectral is flat-to-narrower there (quarter beats law
by 0.054+-0.186, unresolved) and law*sqrt2 is catastrophic for spectral at
both densities. One exponent for both families is not established; a
family-specific exponent (reciprocal ~3/4, spectral ~1/4-1/2) is the retry.
No PR: absolutes far above queued patunz states on these cells.
