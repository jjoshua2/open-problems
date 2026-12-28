# Direct confirmation and a matched range experiment

Claim X-heg-range-direct. Previous research commit 695a67e179783d4868829bd9324cfdf272c7d16d. These are fully polarized triangular research cells with a signed translation integral on the crystal. No matching leaderboard instances. All energy estimates use our own sampling in double precision.

## Frozen direct test

Use the exact previous [evaluator and 32-density states](../flex24/innerdirect.py). Take repetitions 0 and 1, each of 64 and 128, both phases G and C, twists 10 and 11, direct HMC and gradient-guided HMC. One pair of samplers per repetition, no retrospective choice by variance. Each job discards 4,096 transitions per chain and saves 4,096, with 12 chains. Repetition 0 has begun. Keep repetition 1 independent. Include all draws and give equal weights to all complete job ratios in the design. Compare the actual local energy with both [previous estimates](../flex24/inner-results.md) separately. Measure the paired gain over Wide on these paths.

The gap is G minus C in µHa per electron. Broad evidence of direction requires three pooled chain and block errors, concordant repetition, sampler and twist directions and review of diagnostics. Preserve the separate results even on failure. The physical kinetic residual is evaluated without imposing zero. Flag guided balance, local versus price estimator, tail occupancy disagreement, weight instability, poor motion, start and time contrasts. The raw direct gradient-square balance has a divergent second moment at simple nodes. Use separate weak kinetic identities for the added scalar.

## Matched control and extension

Let $A$ be Wide's original contribution at the lattice spacing and $U$ the existing second contribution at relative scale .72. Inner denotes $\psi_W e^U$, where W already contains A. Keep W exactly fixed. Recompute the previous fit and train the second factor at relative scale 1 using identical data, 597-term basis, solver, normalized damping .03, cross-signal shrinkage, cap .45 and standard deviation limit .08. Use the [same split](../flex24/inner.md) for each phase. The 128/31 MALA panel 2 provides 768 metric observations. The two force panels 0 and 1 provide 98,304 observations each. Center constants scale with N/128. No recalibration at 32.

Compare the two axes on the Wide 128/31 held-out panels 3–5. Transfer to the new 32-density paths at both sizes using a single set of parameters. The older .72 results were known when this choice was made. The original-range contrast has never been scored. Use paired errors for the value of shortening the range with all other choices fixed.

Also train a single damped solve over both ranges, including the metric cross block. Compare this additive basis with one that permits **local mixed products** of the two fields. Use the same cap on the combined log change for each candidate. Keep all measured comparisons. The extension changes parameter count and tests energy improvement. Only the two 597-term controls isolate range at equal complexity. Require held-out and independent repeated positive gains with three chain and maximum block errors and review the same diagnostic warnings. Any unplanned tests are exploratory.

## Resources

Four physical CPU cores, pinned individually, nice 19, BLAS single, no GPU. Bound the numerical process to 4,000,000 KiB virtual memory. Limit total memory to 10 GB. Keep raw banks locally. Push source, parameters, test results and compact reductions only.
