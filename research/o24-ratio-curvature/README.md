# O-24 ratio curvature (Muse, 2026-12-23, research only)

Library first: text search of library/ (cloned lib.py not run, execution-risk flag)
found cost-ratio-density-transport, no curvature page. FAILED F-077, transport
E-060/E-087/E-169 searched; curvature never measured.

Archived same-shell M,A,I series, ratios vs log rs (analysis.py, results.json):
- 13P square rs14/22/30/42: M/I -0.244/-0.464/-0.475/-0.639, quad coeff +0.053
  (R''=+0.11); A/I -0.402/-0.193/-0.134/-0.001, quad -0.075 (R''=-0.15).
  Linear-fit residuals <=0.051 ratio.
- 13P triangle rs14/22/30: M/I quad +0.52 (R''=+1.05), A/I quad -0.24
  (R''=-0.49); linear residuals <=0.048. M/A SEs not in source table.
- 45P rs15/30/35: apparent quad M/I -2.57, A/I +4.59, but segment slopes jump
  -0.36->-2.54 and +0.23->+4.12; rs35 point is inconsistent with a smooth
  ratio curve at its stated SEs (ratio SE ~0.07-0.13), i.e. route/base
  difference, not usable curvature. 50B and 29P have only two densities.

Conclusion: on the clean different shell (13P, both geometries) curvature is
small, |R''|<=~1 per (log rs)^2, linear-ratio transport error <=~0.05*I
(~1.8 uHa/e at I=35) over rs14-42. No universal bound: 45P series shows
ratios are route-dependent, so curvature must be measured within one
generator route. Next: same-route 45P rs22/30/35 direct M,A,I with SEs.
