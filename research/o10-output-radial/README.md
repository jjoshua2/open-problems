# O-10 output radial correction, both outer families at fixed density

Preselected width w=0.25*rs. Cell 21P rs40 (w=10 bohr), fresh seed 2026122301,
24 chains x 80 retained base draws (spread+compact starts), paired reweighted
estimator identical to radial_fix.py, same draws for both families.

| family | base µHa/e | +radial µHa/e | saving µHa/e | ESS |
|---|---:|---:|---:|---:|
| reciprocal | -24486.559 | -24486.861 | 0.302 ± 0.045 | 0.540 |
| spectral | -24477.519 | -24477.721 | 0.202 ± 0.084 | 0.643 |

Both gain >2SE at the same w/rs: width rule transfers across outer families
at fixed density (success criterion in claim). Splits all positive
(reciprocal 0.286-0.319, spectral 0.120-0.286). Note w=0.25rs is suboptimal
at rs40 vs earlier w=2sqrt(rs)=0.316rs saving 1.336±0.128 on reused draws;
quarter-spacing is safe-positive, not optimal. No submission: absolute
-24486.86 is far above queued PR #39 (patunz+3/4-body) on this cell.

Evidence kind: own sampling, paired reweighted. No direct dressed sampling,
no verifier run. Scripts: o10_fresh.py, o10_eval.py (run in HEG2D-mixed
with its env.sh; radial.so copied from HEG2D-size).
