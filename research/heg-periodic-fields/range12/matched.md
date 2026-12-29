# How much was a new fit worth at the original range?

The original refit control was missing from [the first study](../flex24/inner-results.md). Both control fits here have 597 angular invariants, trained at 128/31 with the same Wide parent, data, centering rule, solver, damping, shrinkage, trust region and cap. The second radial length is the only input changed. Same uses 1, Short uses .72 in ideal lattice spacings. Their supports end at twice these radii. Short is the existing Inner family. The earlier coefficients were reproduced within $1.3\times10^{-14}$ in the normalized error metric. Angles, radial moments and smooth cutoffs are defined in [the previous derivation](../flex24/angular.md).

The table shows positive savings. All numbers are µHa per electron, from signed correlated sampling with one chain SE. The 31 test trajectories are Wide panels 3–5. The 32 tests use two independent repeats on Short, both sampling methods and both twists. All candidate energies use the same [integrated gradient price](estimates.md) and the Wide local energy. The small paired errors are specific to these changes. See [31](data/contrasts31_.json), [32](data/contrasts32_01.json), [first](data/contrasts32_0.json), [second](data/contrasts32_1.json).

| N / $r_s$ | State | Wide → Same | Wide → Short | Same → Short | Short → Joint | Joint → Mixed |
|---|---|---:|---:|---:|---:|---:|
|128 / 31|G|.297 ± .013|1.095 ± .019|.798 ± .012|.191 ± .007|.469 ± .007|
|128 / 31|C|.088 ± .004|.597 ± .011|.509 ± .011|.108 ± .004|.377 ± .008|
|64 / 32|G|.280 ± .009|1.047 ± .015|.767 ± .010|.164 ± .005|.438 ± .005|
|64 / 32|C|.103 ± .004|.568 ± .011|.465 ± .010|.117 ± .004|.356 ± .008|
|128 / 32|G|.345 ± .010|1.105 ± .016|.759 ± .010|.187 ± .006|.422 ± .006|
|128 / 32|C|.111 ± .004|.592 ± .010|.482 ± .010|.113 ± .004|.370 ± .007|

**The second fit helps even at the original range. Shortening the range accounts for most of the gain.** The extra benefit from changing the range at 32 transfers from 64 to 128 to within .008 for G and .017 for C. The combined uncertainty on each size change is about .015. The training predictions for the Same → Short contrast at 31 were .788 for G and .507 for C. The independent 31 measurements are consistent with them. These predictions are local quadratic models. The full 32 energies depend on their different Refit parents.

## What does the second scale add?

In the training kinetic metric the normalized gradient inner products of the two fitted directions are .389 for G and .283 for C. After subtracting the projection on the original scale, the shorter direction has residual gradient prices .727 and .437. Both independent training panels have downward energy slopes on that residual. Half slopes for G are −.773 and −.772, and for C −.469 and −.484. These are linearized, pre-cap diagnostics and use the same panels as the fit. The paired table above tests actual finite changes.

Joint fits both ranges together, using 1,194 terms and the gradient cross block. Mixed adds 866 local products of fields at different lengths, for a total of 2,060. These two extensions change complexity. Only the first control pair isolates scale. Coupling the fields at each particle contributes more than adding the two sets of features without local products. The full Short → Mixed change in the G minus C gap is −.129 ± .012 at 64/32 and −.126 ± .012 at 128/32. This nearly constant change cannot explain the much larger size dependence of the gap.

[Fit for G](data/fitG.json) · [Fit for C](data/fitC.json) · [Basis checks](data/controls.json) · [Training](fits.py) · [Evaluation](contrast.py)

## Precision and exceptions

At 32 the maximum pooled block SE on Same → Short is .012 or less in every phase. The two independent sets of fluid gains at 64 are .758 and .776, and at 128 are .744 and .775. For C these pairs are .459 and .471 at 64, .486 and .477 at 128. Every twist, sampler and repetition average of the matched range contrast is positive. Mixed's lowest weight ESS fractions are .540 and .640, with maxima of 43.24 and 48.80 times the mean absolute scale of the signed normalization. A few jobs have time or start warnings. In particular, seed 70001012 flags the Short → Mixed and Wide → Same savings by time, and 70001111 flags Wide → Same. The 31 held-out set flags six jobs, including all four total energies by start for wideG511. No flagged job was removed. Inspect the complete flags alongside the [direct diagnostics](direct.md). Uncertainty excludes model selection and any sampling bias shared by all runs.

## A second small solve

[Bounded Ritz](ritz.md) allows a signed linear combination with a positive floor of .25. Both optimums reach that floor. The [four-coefficient log fit](explore.md) uses a different bound. Both used the 31 evaluation panels for training. The first 32 results were already seen before designing the log fit. Scores at 31 on those same data are descriptive.

| Size at 32 | State | Mixed → Ritz | Mixed → log fit | Mixed → scale Mixed alone | log fit minus Ritz energy |
|---|---|---:|---:|---:|---:|
|64|G|.2235 ± .0088|.2245 ± .0090|.2061 ± .0096|−.0010 ± .0005|
|64|C|.0136 ± .0017|.0128 ± .0019|.0053 ± .0009|+.0009 ± .0002|
|128|G|.2514 ± .0092|.2535 ± .0096|.2453 ± .0103|−.0021 ± .0007|
|128|C|.0166 ± .0018|.0159 ± .0019|.0078 ± .0008|+.0007 ± .0002|

Most of the additional fluid gain comes from step size. The .08 SD limit shrinks the original G Mixed fit by a factor of .745. Simply undoing this before the cap gains .196 ± .006 at 128. The corresponding C control is identically unchanged. Ritz missed the preregistered .05 threshold in C, so Mixed remained the [direct follow-up](fresh.md). The log family also slightly loses against Ritz in C. Keep those small differences in perspective against the absolute errors and the larger effect of radial flexibility.

[Ritz parameters](data/ritzFit.json) · [Ritz results](data/ritz32_01.json) · [Log fit with held-dynamics checks](data/log31_.json) · [Log transfer](data/log32_01.json)
