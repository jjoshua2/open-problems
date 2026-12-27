# Can one fit procedure transfer where fixed coefficients fail?

The first collective result on #38 raised energy by 0.366 ± 0.037 µHa/e
on transferring all coefficients. The residual at h7 was weak but the
(17,25,26) triple still had a slope. Treat all four samples in the fixed
density test as training data from here on. Keep the fixed transfer's
results including losses.

Apply the same second-order fit, basis, regularization and cap as at rs 40
to each target parent. Use 380301 and 380302 to fit the square at rs 30,
500301 and 500302 for the cube at rs 60. Use all training draws. Compare
both the refitted and the frozen multipliers with each unchanged parent on
new chains after saving the refits. Separate pair-only and triple-only fits
to test whether the energy is coming from the same family of terms. These
subset checks are secondary. Do not retrain on the new chains.

Use 64 chains × 1,536 draws and one proposal per electron per draw on average.
Use collective seeds 380311 and 500311, then single-electron seeds
380312 and 500312. A win on each parent requires a gain exceeding two
pooled chain errors by gradient cost, the same sign on both move families
and a compatible local-energy check. Also test isolated derivatives of the
refitted candidates. Keep the two cells separate and report all results.
These are paired research comparisons, with no change to submitted states.
