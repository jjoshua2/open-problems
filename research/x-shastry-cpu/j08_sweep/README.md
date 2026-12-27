# Shastry-Sutherland J = 0.8 sweep, square_100 (2026-12-26 evening ET)

Evidence: our own sampling. No verifier run: /tmp/op_verify.lock was held by another job's J1J2/square_256_P_0.6 score throughout.

## square_100_P_J0.8_Jd1 (listed -0.449342)

Direct sampling, 32 chains x 400, 12,800 samples per seed:

| state | seed 11 | seed 22 | Hill (seed 11 / 22) |
|---|---|---|---|
| second-order factor, POLY = 1 | -0.442057(3803) | -0.443513(1381) | 10.3 / 1.71 |
| POLY = 0.5 | -0.445707(154) | -0.445854(174) | 1.83 / 1.81 |

POLY = 1 is spoiled by rare outliers (median -0.4466 on both seeds). POLY = 0.5 removes most of that but stays about 0.0036 above the listed -0.449342, and its Hill is about 1.8.

Host retraining: continuing the earlier host for 800 more steps (seed 2, S = 4000) gave -0.442451(182); a fresh neel start (seed 3, 800 steps) gave -0.442594(263). Both match the earlier host -0.442479(204). Retuning the second-order factor on the continued host gives -0.446827(151) reweighted, still about 0.0025 above listed.

A pair function copied from the 16x16 J = 0.7 state by sublattice and displacement gave host -0.182, so that transfer failed.

Not a winner.

## square_64_P_J0.8_Jd1 (listed -0.449829)

Not run. claims/X-effort-trial.md is still open and asks that variational states of this cell be left alone until it closes.
