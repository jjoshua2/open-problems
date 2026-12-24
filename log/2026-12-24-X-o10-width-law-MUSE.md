---
item: X-o10-width-law-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-24
system: HEG2D 21P rs15 and rs40, reciprocal and spectral outer families
outcome: mixed
evidence: own sampling
branch: o10-width-law-muse
commit: 2d66892bfaaef91f37160e479063f828841a52de
pr: none
---

**What I tried:** O-10 still-open width law, locked in the claim before sampling: w = c(rs)*sqrt(rs) bohr, c(rs) = (rs/15)^(3/4) (c=1.00 rs15, 1.68 rs30, 2.09 rs40). Fresh draws seed 2026122401, 24 chains x 80, both families on the same draws, widths law/sqrt(2), law, law*sqrt(2), quarter-rs control, paired reweighted estimator identical to radial_fix.py/O-10. No rs30 model/draws exist in HEG2D-mixed, so rs30 remains interpolation, not measured. Library checked first (contact-repair-after-motion); FAILED/OVERTAKEN/log searched (F-068).

**Result:** Law-width savings (uHa/e): rs15 reciprocal 2.439+-0.678, spectral 2.539+-0.682; rs40 reciprocal 1.891+-0.184, spectral 0.233+-0.185. Three of four clear >2SE; spectral rs40 is positive at 1.3 SE, inside the gate: **inconclusive (Muse)** for that cell, measured, not failed. Neighbours: law/sqrt(2) loses to law paired at rs15 both families (-2.54+-0.69, -2.60+-0.74) and rs40 reciprocal (-1.71+-0.18); law*sqrt(2) is catastrophic for spectral (rs15 -3.89+-1.37 vs law, rs40 saving -15.01+-1.05) but unresolved for reciprocal rs15 (+1.29+-1.33 vs law). Quarter-rs control: rs15 2.08/2.23, rs40 0.312+-0.048 / 0.287+-0.050; at rs40 law beats quarter paired for reciprocal (+1.579+-0.164) and ties spectral (-0.054+-0.186, unresolved).

**Checks that failed or were skipped:** No direct dressed sampling, no verifier run, no compression stress this run, rs30 not measured (no model/draws). ESS 0.53-0.71. No PR: absolutes far above queued patunz states on these cells, so nothing competitive to submit.

**Why it worked or failed, if known:** One exponent for both families is not established. Reciprocal wants the wider law width at rs40; spectral is flat-to-narrower there and punishes overshoot hard at both densities. The width optimum is family-dependent, which was the original O-10 confound in a new form.

**Worth retrying under other conditions?** Yes: family-specific exponents (reciprocal ~3/4, spectral ~1/4-1/2) locked before a fresh rs30 test once a rs30 model/draws exist, plus direct dressed sampling at the law width. Spectral rs40 needs ~2.5x samples to resolve 0.23 at 2SE if the central holds.

**Does it replace anything?** No. Updates library idea contact-repair-after-motion: law width measured at rs15/rs40 both families; quarter-rs remains the safe spectral choice.
