# Forecast written 2026-12-23 before sampling 74 electrons at rs 30

Rule under test, no fitted number: keep the electrons where the state puts them, and hand out the spins with
probability |D_up D_down|^2 of free electrons (plane waves, no backflow, no pair factor).

Seen so far: 58 electrons at rs 1, 5, 20, 50 and 42 at rs 20. The rule gives the peak of the spin structure
factor at rs 1 and 20 (1.038 +- .011 against 1.048 +- .007, 1.336 +- .024 against 1.355 +- .010, both at q rs = 2.327),
misses at rs 50 (1.163 +- .016 against 1.423 +- .011) and at small q at rs 5 (.92 against .63 near q rs = 1.3).

Forecast for 74 electrons, rs 30:
1. Best packaged state (exchange, -31887): peak within 5 percent of the rule, root-mean-square miss over shells with q rs > 1.9 below 0.06.
2. The worse state in the same cell (transfer-spin3, -31800) misses by more than the better one, over all shells.
If 2 fails, the misses at rs 5 and 50 are not simply poor states and the rule is not a target for them.
Wed Dec 23 20:27:00 UTC 2026

# Outcome of the first forecast

Part 1 failed. Peak 1.262 +- .026 against 1.432 +- .015 from the rule (12 percent, limit was 5), rms miss .080 (limit .06).
The miss grows smoothly with rs in all cells, so free exchange is too strong at low density. Part 2 is still to be measured.

# Second forecast, written before looking at the spins of these cells

New rule: spins at fixed positions follow |D_up D_down|^(2 alpha), alpha = 0.892 - 0.082 ln(rs).
Fitted by swap likelihood on eight cells (58/1, 26/5, 26,42,58/20, 74/30, 26,42/50). 58/5 and 58/50 were left out of the fit after
seeing that they are not pure singlets (<S^2> = 3.6 +- .7 and 4.7 +- .8); with them the fit is 0.885 - 0.087 ln(rs) and chi2 rises from 7.3/6 to 30.6/8.

Forecast of alpha, allowed miss .04 (twice the scatter in the fit):
42/5 0.760, 26/10 0.703, 58/10 0.703, 26/30 0.613, 42/30 0.613.
Control: the constant 0.669 (best single value of the fitted cells) must do worse in total.
Wed Dec 23 20:36:23 UTC 2026

# Outcome of the second forecast

| Cell | Forecast | Measured | |
|---|---:|---:|---|
| 42/5 | .760 | .760 +- .015 | right |
| 26/30 | .613 | .590 +- .019 | right |
| 42/30 | .613 | .652 +- .014 | right, just |
| 26/10 | .703 | .645 +- .019 | wrong |
| 58/10 | .703 | .614 +- .023 | wrong |

Sum of squared misses .0133, control (constant .669) .0184. The trend holds, the formula does not: 2 of 5 are outside the allowed miss.

Controlled test at 26/30, same positive factor, three sets of zeros (vmc / fixed-node projection):
plane waves .816 +- .023 / .831 +- .023, first backflow .717 / .729, refitted zeros .618 / .586. So alpha follows the zeros,
not the positive factor, and projection does not move it. It drops as the zeros improve.

# Third forecast, before sampling

alpha measures how far the zeros have moved from those of plane waves, so in one cell the state with the better zeros has the lower alpha.
74/30: transfer-spin3 (-31800) must have a higher alpha than the exchange state (-31887, .649 +- .013).
Wed Dec 23 21:06:35 UTC 2026
