# N-01: sc_54 yardstick — frozen BCC54 singlet at rs 50 and 100

Research only, own sampling. Claim `claims/N-01.md` on research-index
(204e358). Library checked first by reading library/INDEX.md and the
density-triangles / backflow-for-large-cells / pair-cusp-with-backflow
pages (the cloned `library/lib.py` was not run: execution-risk check on
the clone; search was by text). FAILED.md / OVERTAKEN.md / log/ searched:
no prior yardstick run of this state.

## Method

State: iter2 BCC54 exact S=0 singlet pencil + smooth backflow +
pair/three-density correlations, translation-projected
E_trans = -8467.411 +- 0.169 uHa/e at rs 90 (20 direct chains).
In scaled coordinates x = R/rs the wavefunction is rs-independent, so
the iter2 direct bank is an exact direct sample at every rs; only
E_loc changes: E(rs) = 1e6/rs^2 * (-0.5 lap + rs * Ewald)/N.
Evaluated 200 configs/chain x 20 chains; lap recovered per config from
E90 and Ewald. Translation gain: potential is translation-invariant and
kinetic scales 1/rs^2, so gain(rs) = gain(90)*(90/rs)^2 with
gain(90) = 5.281 +- 0.016. Chain-mean SEs.

## Results (uHa/e)

| rs | pinned | trans gain | E_trans | published sc_54 | gap |
|---:|---:|---:|---:|---:|---:|
| 50 | -14224.58 +- 2.10 | 17.11 | -14241.69 +- 2.10 | -14501.5 +- 0.1 | +259.8 +- 2.1 |
| 90 | -8461.48 +- 0.36 | 5.281 | -8466.76 +- 0.36 | — | — |
| 100 | -7678.21 +- 0.40 | 4.278 | -7682.49 +- 0.40 | -7692.03 +- 0.05 | +9.54 +- 0.40 |

Subsample rs90 pinned is 0.65 above the full-bank -8462.131 (first
800/900 records per chain); gaps inherit at most ~2 uHa/e of that at
rs50, ~0.5 at rs100. Published values are as quoted in BACKLOG N-01;
cell/twist match assumed from N-01, not re-verified against the paper.

## Reading

At rs100 the frozen crystal singlet family sits only ~9.5 uHa/e above
the published neural value — competitive. At rs50 it is ~260 above:
either the published state is a fluid and the crystal has melted, or
the frozen rs90 parameters are far from optimal at rs50 (both likely).

## Reweighted rescaling scans (1000 configs, paired, exploratory)

- Backflow x1.5: -23.0 at rs50 (ESS 0.93); x0.5: -0.59 at rs100 (ESS 0.91).
  Backflow worth ~98.5 at rs50, ~2.5 at rs100 (x0 vs x1).
- Density coeffs x2: -16.2 at rs50 (ESS 0.73); x1.5: -11.1 (ESS 0.93).
  Density terms worth ~34.7 at rs50, ~2.7 at rs100.
- Envelope x0.7: -104 at rs50 but ESS 0.073 — direction only, not a number.
- Sigma (orbital width) changes collapse ESS (<=0.026): reweighting
  cannot price orbital width; direct sampling needed.
- Pattern: correlation coefficients want to grow as rs falls
  (roughly with 90/rs), shrink as rs rises. Even stacking the reliable
  gains (~40) leaves rs50 ~220 above published: refit alone within
  this crystal family will not close it; a fluid nodal structure is
  the likely missing piece at rs50.

## Next

Direct-sample a refit at rs100 (backflow x0.5 + density refit) to test
whether the 9.5 gap closes; at rs50, compare a fluid (plane-wave
determinant) singlet pencil instead of the BCC-localized one.

## Files / repeat

eval_yardstick.py, scan_refit.py, results.json, scan.json here.
They import the iter2 evaluator modules (state.py, fast_eloc.py, ...)
copied alongside; parameter files are read from sibling workspaces
(qmbl-pencil-backflow-refine, qmbl-pencil-density-shells,
qmbl-pencil-e3-direct, qmbl-pencil-iter2 bank), not in this branch.
```
cd ~/workspace/qmbl-n01-yardstick
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u eval_yardstick.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u scan_refit.py
```
