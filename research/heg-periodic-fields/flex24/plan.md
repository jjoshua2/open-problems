# New Flex chains, kinetic sampling, and local angular correlations

Research only. Reserved [X-heg-flex-tail](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-flex-tail.md). Parent c8b932d92262c04d91c1c047c6580482bd360de4. All spins up, triangular torus, final twists 10 and 11 at equal weights, scaled coordinates. Use float64 and µHa/e. No leaderboard instance or submission is represented by these cells.

## Locked tests

Run the previously specified [Flex confirmation](../motion/replay.md#independent-flex-confirmation-to-run-next) and [fresh tail tests](../motion/tailpair.md) in one sequence, on a clean export of that parent. The primary runs started on 2026-12-27. Preserve the original interpretation and all arms, including any missed signs, failed controls and split warnings.

* At N=128 and rs=31 the fluid minus projected crystal gap is negative for a fluid advantage. Use A3–A8 for the absolute test, 12 × 8192 per phase and twist per stage. Require overall conventional and bounded gaps beyond three chain and block errors with consistent signs at each twist, in each half and by sampler, and acceptable diagnostics. Revisit any important disagreement independently of energy. Do not change the fit for this comparison. Earlier A0–2 stay separate.
* Fresh, separately sampled Mobile and gradient-guide arms on Refit64, Refit128 and Flex128 at 31. The primary indicator is q > 30N, with q the squared scaled gradient of the log amplitude. A gap outside two chain errors is a warning. No inference from unbounded direct balance errors alone. Also test a bridge estimator of the relative normalization and kinetic balance using those same starts. Keep it secondary. Compare 1.5-power decay predictions for a simple nodal surface in the direct law to weighted tail probabilities and raw guide occupancies over increasing thresholds.

## Additional energy experiments

These decisions use the previous fit history. The new direct campaign has begun. No new energy results were inspected in choosing these splits. The additional experiments reuse the fixed primary campaigns without changing them.

1. Add a translation-invariant scalar log amplitude made of rotational invariants of neighboring charges at a smooth cutoff. Probe radial changes, angular powers and angular products with total harmonic index zero. Use the full model as the candidate. Compare a lower-order control separately. Smoothly cap the change in total log amplitude at ±.45 for a global bound on the squared ratio. The factor is positive and leaves every Flex zero unchanged.
2. For both phases use only previously sampled A0–A2 to set a kinetic metric, and A3 and A4 for independent forces at the same two twists. Train with the bounded crystal proposal. Use the off-diagonal estimate of signal to shrink the step. Test on A5, then A6–7 (HMC) and A8 (Langevin). Use disjoint samples per evaluation, no validation refit, no tuning to a twist. Require a positive savings by three chain and block errors on the initial and repeat estimates with sound diagnostics to call a confirmed change. Compare the two crystal shift schemes. Distinguish reweighted energy changes from direct measurements.
3. Before examining the smaller-cell changes, freeze the transfer of the fluid's local fit to the Refit64 fluid. Retain physical distance in units of the triangular lattice spacing and coefficients per center. Recenter the cap using the training centering constant times the particle-number ratio. Score separately on the new direct and guided arms. They have a different parent at 64. Treat this as an out-of-sample test of the correction only.
4. As time allows investigate additional density refits, signed comparisons after a new nodal update and independent energy checks. Document any extra choices based on observed data as exploratory. The direct campaign remains the reference regardless of any new variational gains.

## Operational limits

Pin one worker per CPU on four distinct physical cores (16,18,20,26 here), nice 19, OpenBLAS single, passive wait, CPU only. One numerical job at a time with a 4,000,000 KiB address-space ceiling. Save models, seeds and compact job reports. Build products and the large reproducible path banks remain local.
