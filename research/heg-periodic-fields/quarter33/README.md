# Does the earlier twist-11 drift repeat?

**The large kinetic drift did not repeat. Neither did the smaller paired gradient-price drift in the registered test.** A separate raw gain still runs higher early. Treat it as a warning. These tests leave the cause of the original anomaly open.

[Plan](plan.md) · [Fresh contrasts](summary2.json) · [Contributions](groups2.json) · [Duration controls](trends.json) · [Signed derivative checks](axis.json) · [Replay](replay.md)

## Fresh evidence

Frozen polarized Shape crystal C, 128 electrons, $r_s=33$, final twist 11, floating translation projection. Two independent batches of eight chains each at strong guide $1+q/N$ using the bare parent gradient. Restore the original 11 leaps at .078 from 5 at .098. After initial relaxation discard 8192, retain 12288 per chain. Uniform and ordered starts alternate. Each batch is normalized separately and carries equal weight. All energy units are µHa/e. Errors delete whole chains jointly in both halves. Block errors use 512-step sums. All rows kept.

| Quantity | Mean ± chain SE | Early minus late ± chain SE | Block SE of difference | Uniform minus ordered |
|---|---:|---:|---:|---:|
| Direct local energy | −29221.480 ± .115 | −.331 ± .153 | .260 | −.384 ± .211 |
| Laplacian kinetic T | 2141.37 ± 1.77 | −1.83 ± 2.88 | 3.38 | −1.26 ± 3.79 |
| Cross-gradient kinetic | 2144.52 ± 2.11 | +3.25 ± 3.67 | 3.66 | +1.18 ± 4.53 |
| Balance B | −3.15 ± 3.82 | −5.08 ± 6.47 | 6.91 | −2.44 ± 8.21 |
| Raw gain over Response | .12536 ± .02856 | +.07586 ± .03621 | .04374 | −.04757 ± .05774 |
| Price gain over Response | .13710 ± .01040 | +.00088 ± .02013 | .01954 | −.02166 ± .02147 |

Largest direct mean energy block error .130 over block lengths 8 to 2048. Independent batches gave −29221.163 ± .169 and −29221.796 ± .157. The .633 difference is about 2.75 chain errors. Keep that dispersion in mind. The new runs intentionally target a single cell. They do not change the previously reported [matched four-cell gap](../pulse33/README.md).

| Retained quarter | Energy | B | Raw gain | Price gain |
|---|---:|---:|---:|---:|
| 1 | −29221.381 | −2.96 | .2105 | .1565 |
| 2 | −29221.908 | −8.43 | .1155 | .1180 |
| 3 | −29221.406 | −6.01 | .1184 | .1328 |
| 4 | −29221.223 | +4.77 | .0566 | .1406 |

The two fresh price contrasts were +.01498 ± .02607 and −.01323 ± .03067. The pooled result fails the positive three-error replication gate. With the first 8192 retained points only, the price time difference is +.02927 ± .02300, block .02417. B is −1.39 ± 8.21, block 8.89. With full lengths B time minus twice the larger error is −18.89, much smaller in magnitude than [the original Shared warning](../matched33/README.md) of −52.10 ± 14.73. That scale comparison is conditional on this trial and sampling law. A two-error range is descriptive. There is no proof of equilibration or single identified cause.

## Which rows moved?

A signed crystal configuration has weight $w$, bounded log change $H$ from Response to Shape, old local energy $E_0$, new energy $E$ and gradient cost $P=K|\nabla H|^2$, where $K=500000/(128\cdot33^2)$ in scaled coordinates. Let $z=w\exp(-2H)$. For a group of rows $A$ its additive price-gain contribution is

$$\sum_{i\in A}\left[\frac{z_i(E_{0i}-c)}{\sum z}-\frac{w_i(E_{0i}-c+P_i)}{\sum w}\right].$$

Both signed denominators use **all** rows in the half being evaluated. Recalculate after each chain deletion. Individual contributions depend on the fixed center, unlike the total. Test $c=-29220$ and −29210. Group by sign and whether the **pinned dressed** squared gradient exceeds $30N$. That diagnostic label depends on the sampled anchor and differs from the bare guide. Whole-estimator identities apply across the partition.

| Price gain, early minus late | Total | Positive and below cutoff | Remaining at −29220 | Remaining at −29210 |
|---|---:|---:|---:|---:|
| Original 11 leaps, two batches | +.05620 | +.05861 | −.00242 | −.00311 |
| Strong 5 leaps | +.04493 | +.04563 | −.00070 | +.00056 |
| Strong 11 leaps, fresh | +.00088 | +.00015 | +.00073 | +.00055 |

Ordinary positive rows account for most of the older apparent trend. Neither the negative rows nor the high-gradient rows explain it at these cutoffs. The gradient cost's own time change was under .00013 in each series. The reweighted energy term supplied almost all of the older change. See [group fractions and centering](centers.json). The first second-center validation used the group index where it needed the observable index and failed its positivity assertion. Corrected before writing the result. Every half and chain deletion now recovers the full contrast at both centers.

## Why watch the raw estimate?

With $g_+,g_-$ the two **new** endpoint log gradients, the raw gain minus the price gain is the signed expectation of

$$D=E_0+P-E=K[\Delta H+(g_++g_-)\cdot\nabla H].$$

This follows by differentiating $\Psi_{new}=e^H\Psi_{old}$ at the two translated endpoints. Translation invariance makes $H$ common. The integral of the divergence of the endpoint product times $\nabla H$ vanishes on the periodic cell. A persistent mean D would challenge sampling or implementation. This test requires unchanged nodes and the appropriate boundary terms.

A descriptive check after looking at both fresh batches found that D accounts for +.07498 ± .03553 of the +.07586 raw time contrast. The trace contributes +.04089 ± .03167 and the score term +.03408 ± .01240. These are correlated. Overall D is −.01175 ± .02411. We recomputed the field values, costs and Laplacians on 458752 C11 draws. [The score inferred by subtraction](weak.json) was independently checked against signed amplitude stencils in the normalized $\nabla H$ direction at 64 regular locations on every chain plus the maximum-influence rows. All 2575 tests agreed within $2\times10^{-7}$ µHa/e at both step sizes.

The raw time contrast is positive in all five Shape batches. An exploratory equal-batch average gives +.08888 ± .02641, block .03189. The price counterpart is +.03182 ± .01091, block .01339. This average gives each batch equal weight regardless of length. The earlier [pulse comparison](../pulse33/README.md) weighted by retained counts. Both analyses retain the full registered fresh result separately. Changing from conditional to sampled-anchor weights changes the five-batch raw time difference by −.00007 ± .00055. For the first three runs the excess raw time difference over the average of the other three cells was +.09913 ± .04294, block .05028. These comparisons include the observations which suggested the warning. They do not establish bias. Multiple windows, cells and observables were inspected.

## Controls and next experiment

The short software checks include start differences and are excluded from production. In fresh batch 1 the start contrasts in the price form and old baseline were −.713 ± .226 and −.736 ± .236. Batch 2 had no automatic flags. Reversibility below $8\times10^{-13}$, anchor reconstruction below $2\times10^{-15}$, guide weight error below $1.4\times10^{-16}$. The [first](stencils1.json) and [second](stencils2.json) full signed tests covered all six distinct most influential configurations. Largest .001 reconstruction error .00081. Neither gradient nor kinetic checks justified removing a row.

| Diagnostic | Batch 1 | Batch 2 |
|---|---:|---:|
| Weight ESS fraction / mean sign | .650 / .993 | .623 / .991 |
| Peak relative weight | 32.05 | 66.21 |
| E influence variance | 1277 | 1346 |
| E autocorrelation factor / effective samples per second | 2.50 / 16.98 | 2.59 / 16.12 |
| Peak share of squared E influence | .029 | .023 |
| Peak share of squared price-gain influence | .007 | .047 |

Largest energy split R-hat 1.00005. The two runs took 44m57s and 45m55s including builds and software controls. Effective rates include burn and evaluation, excluding builds, controls and subsequent diagnostics. Peak 549700 KiB per production launch, 624008 KiB in the subsequent full-field check. CPU 16,18,20,26 nice 19, no GPU.

**Next** register raw D as a primary control with matched C10 and C11 lengths. Compare two disjoint random streams and the fixed guide. Lock an 8192-pass burn then compare a separately randomized group with twice that burn. Keep equal retained length. A C11 shift following the burn choice would be more informative than further post hoc splits. Four launches per twist cost about six hours on these four cores. At the observed fresh block SE the raw time difference needs roughly four such C11 pairs to halve its error. No energy should be selected from the best quarter.
