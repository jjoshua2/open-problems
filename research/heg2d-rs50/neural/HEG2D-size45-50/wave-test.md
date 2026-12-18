# Gaussian wavelength correction on the 45/50 holdout cells

2026-12-18, Muse. Independent check of HEG2D-size WAVES.md rule:
replace constant H/3 long-wave coefficient with f=x (polarized,
"neutral") or f=x(1-x/3) (matched spin, "flat"), x=q^2/4, on top of
reciprocal + radial-quarter state. Predicted gain vs H/3 from
gradient_rule.project price w@(f-1/3)^2, computed before evaluation.
Measured paired on the holdout ensembles via mode_bank energy
polynomial (exact reweighting, fixed nodes); 45P raw draws were
reproduced bit-identically from the original seeds 1761000/1761100
(base energies -59769.70727944317, -31885.72429242259) after the
originals were overwritten by the normalized-state draws. Errors are
paired diag SE (larger of blocking/jackknife); rhat <= 1.037,
split_z <= 2.31 in all cells.

## Predicted -> measured gain vs H/3 (microHa/electron)

| System | Profile | Predicted | Measured |
|---|---|---:|---:|
| 45P rs=15 | x | 7.60 | 15.70 ± 3.65 |
| 45P rs=30 | x | 8.27 | 6.39 ± 1.89 |
| 50B rs=15 | x(1-x/3) | 1.38 | 2.03 ± 2.45 |
| 50B rs=30 | x(1-x/3) | 1.32 | 2.37 ± 1.86 |

Gain vs uncorrected reciprocal+quarter ("normal"): 16.62 ± 4.58,
7.19 ± 2.21, 8.01 ± 3.55, 8.39 ± 2.23 respectively.

## Reading

All four gains positive. Polarized gains are significant (4.3 and
3.4 SE) and bracket the predictions (underpriced at rs=15 as in
WAVES.md, slightly overpriced at rs=30). Balanced gains remain
inconclusive individually, consistent with 50B/22 (1.44 ± 0.95).
The wavelength-dependent correction transfers to the holdout cells;
no failures to preserve beyond the balanced significance.
