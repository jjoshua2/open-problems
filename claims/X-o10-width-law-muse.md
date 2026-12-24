---
item: X-o10-width-law-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-24T04:40Z
branch: o10-width-law-muse
---

**Plan:** O-10 still-open half: preselected width law for the output radial correction, w = c(rs)*sqrt(rs) bohr with c(rs) = (rs/15)^(3/4) locked before sampling (c=1.00 at rs15, 1.68 at rs30, 2.09 at rs40). Fresh draws (seed 2026122401, 24 chains x 80) at 21P rs15 and rs40, both outer families (reciprocal, spectral) on the same draws, widths c in {law/sqrt(2), law, law*sqrt(2)} plus quarter-rs control, paired reweighted estimator identical to radial_fix.py / O-10. No rs30 model/draws exist in HEG2D-mixed, so rs30 is interpolation between the two measured densities, stated as such.

**What would count as success, and as failure:** Success: law-width saving >2SE for both families at both rs15 and rs40, and law not beaten by either neighbour width by >2SE of the paired difference. Failure (resolved negative): law saving <=0 at >2SE for any family/density, or a neighbour beats law by >2SE paired at both densities (exponent wrong). Measured but inside error bars = inconclusive; not measured/blocked = unresolved. Neither is failed.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative. Never merge inconclusive and unresolved -- audit by model needs to know whether a number exists.

**If this retries something in FAILED.md or OVERTAKEN.md:** O-10 log (2026-12-23-O-10-MUSE) still-open width-law test; F-068 contact patch negligible. Different: width law locked across densities, fresh seed, neighbour widths for exponent check. No PR expected: absolutes far above queued patunz states on these cells; submit own PR only if a competitive state emerges.
