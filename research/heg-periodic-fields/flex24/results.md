# From Flex to the first two angular fits at 128/31

All results in µHa/e on the polarized triangular research torus. G is the fluid. C is the translated crystal. Average final twists 10 and 11 equally. A positive gain is parent minus candidate. Give one delete-chain error after ±. A block column is the largest reported block error for that contrast. [Plan](plan.md) · [Methods](angular.md) · [Checks and first failures](checks.md) · [Full step](step.md)

## The original Flex comparison

The [fresh A3–A8 test](../motion/data/freshA3A8.md) retained 2,359,296 observations in 288 chains. G minus C was **−.0257 ± .0745**, with maximum block error .0786. At 10 the difference was −.153 ± .108 and at 11 it was +.101 ± .103. The bounded proposal on these same draws gave −.0037 ± .0784. Neither met the sign test. HMC and Langevin separately were inconclusive. A previously favorable [indirect estimate using other chains](../motion/samechains.md) does not supersede the fresh comparison. The original reports retain the raw fluid kinetic, start, time and long-weight warnings. See [new tail results](kinetic.md).

## Smaller capped fit

The 151-term scalar factor keeps all Flex zeros. The held-out A5–8 banks are part of the direct comparison. Neither A5–8 nor the independent kinetic paths trained the factor. Every estimate in this section uses the energy identity with a gradient price. [Fit G](data/angularG.json) · [Fit C](data/angularC.json) · [Paired tables and splits](data/angularPool.json)

| Data | G gain | C gain | G minus C | Gap block |
|---|---:|---:|---:|---:|
| A5 | 2.543 ± .020 | 1.913 ± .016 | −.607 ± .212 | .202 |
| A6–7 | 2.586 ± .012 | 1.908 ± .013 | −.757 ± .122 | .128 |
| A8 | 2.576 ± .017 | 1.902 ± .020 | −.820 ± .190 | .209 |
| All four | 2.573 ± .009 | 1.908 ± .009 | −.735 ± .094 | .095 |
| All four bounded | 2.573 ± .009 | 1.905 ± .011 | −.693 ± .100 | .100 |

G = −30959.300 ± .065, C = −30958.564 ± .068 with ordinary shifts. The savings reproduce on each set well beyond three chain and block errors. The maximum relative weight of the conventional crystal remains above 100 in two jobs. The bounded runs pass the weight checks. In the original ordinary estimator the lower-order radial pair fit saved −.00007 ± .00032 in the fluid. Power products saved .942 ± .009. The third-degree products added **1.631 ± .008** over powers, compared with **1.388 ± .007** in the crystal. The products include both angular and zero-angular-index density terms. Separating those needs a nonlinear density control.

### Same coefficients on independent trajectories

| Parent | Mobile gain | Guide gain | Largest block errors |
|---|---:|---:|---:|
| [Refit64](data/change_refit64.json) | 2.538 ± .019 | 2.575 ± .015 | .019 / .017 |
| [Flex128](data/change_flex128.json) | 2.603 ± .019 | 2.580 ± .017 | .019 / .018 |
| [Refit128](data/change_refit128.json) | 2.648 ± .017 | 2.627 ± .017 | .018 / .018 |

There were individual start and time flags, including one Flex128 cubic start split +.228 ± .061. All 48 jobs passed a [second reduction](recheck.sh) including exact equality of every non-timing value. I extended the shell launcher while the first pass was active. That shell read part of the new file after the old case had completed and failed on a trailing token. The three original Python jobs exited successfully. The static launcher passed syntax checks and a complete fresh replay on the same paths.

## Full step

The first gains were close to the quadratic prediction. [Full](step.md) takes the unshrunk direction and doubles the cap. This choice followed inspection of Small gains. Its own independent tests include a direct calculation of the signed local energy. They have no draws in common with the forward test.

| Source | G minus C | Gap block | G gain vs Flex | C gain vs Flex |
|---|---:|---:|---:|---:|
| [A5–8 forward](data/forward.json) | −1.403 ± .094 | .097 | 3.688 ± .019 | 2.356 ± .015 |
| A5–8 bounded | −1.361 ± .101 | .102 | 3.688 ± .019 | 2.353 ± .017 |
| [Direct 0](data/fullPool01.json) | −.895 ± .276 | .321 | 3.746 ± .182 | 2.348 ± .118 |
| Guide 1 | −2.690 ± .265 | .318 | 3.804 ± .147 | 2.192 ± .132 |
| [Direct 2](data/fullPool23.json) | −1.599 ± .319 | .326 | 3.526 ± .137 | 2.385 ± .132 |
| Guide 3 | −1.764 ± .253 | .331 | 3.951 ± .125 | 2.364 ± .148 |
| [0–3 together](data/fullPool0123.json) | −1.737 ± .140 | .161 | 3.757 ± .075 | 2.322 ± .066 |

The fresh ordinary local energies are G = −30960.472 ± .094 and C = −30958.735 ± .104. The corresponding forward estimates from A5–8 are −30960.415 ± .066 and −30959.013 ± .067. The signed gradient-price comparison on Full paths gives gains 3.749 ± .038 and 2.342 ± .029. This last check shares paths with the fresh local energies. The independent repeats support a substantial improvement over Flex and favor G at both twists. A5–8 retained conventional weight warnings. The first direct gap misses three block errors. Guide 1 alone misses three errors for the extra crystal improvement over Small (+.300 ± .130). The aggregate sign is credible in this trial comparison but sampler heterogeneity limits the absolute precision. Do not choose the most favorable of these estimates.

### Check the gap discrepancy

[Common-law weighting and new translations](overlap.md) yield the following **direct minus guide differences of gaps**. The four columns use the same underlying paths. [Machine results](data/overlap.json)

| Repeats | Original | Three shifts | Pinned | Common pinned law |
|---|---:|---:|---:|---:|
| 0 vs 1 | +1.795 ± .382 | +1.564 ± .389 | +1.533 ± .377 | +1.557 ± .380 |
| 2 vs 3 | +.165 ± .407 | −.005 ± .389 | +.141 ± .374 | +.159 ± .379 |
| Both | +.980 ± .279 | +.780 ± .275 | +.837 ± .265 | +.858 ± .268 |

The conditional versus sampled-anchor correction changes the combined three-shift contrast by −.0013 ± .0037. Three shifts reduce the initial discrepancy, yet the pinned energy difference survives without projection. The initial offset also survives the common-law comparison. The second pair does not replicate that offset. It changes both step and trajectory length. The observations are consistent with a substantial sample fluctuation or a mixing problem. Neither an error in the new Laplacian nor a translation weight alone explains these checks. Individual warnings include a G010 gain start split, C111 energy time split, G310 local-minus-price −.467 ± .112, and C310 gain and identity time splits. Do not assume all direct and guided paths are exchangeable.

Mean Bragg power in Full on these paths was .01177 ± .00002 in G and .07003 ± .00010 in C. This verifies a difference in charge order on this torus. Both wavefunctions are fully spin polarized. This comparison cannot determine a spin transition or establish an intermediate phase.
