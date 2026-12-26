# Independent fluid and crystal sampling at 128/31

[Plan](plan.md) · [Equations](method.md) · [Direct results](data/gap345.json) · [Digest](data/digest.json) · [Replay](handoff.md) · [Previous study](../grid/README.md)

**The fresh comparison is inconclusive.** The polarized fluid is slightly lower in each of three repeats. The combined gap is −0.194 ± 0.115 µHa/e, or about 1.6 block errors. At this cell size the states are plainly different in charge order. The energy ordering is much harder to establish.

## Independent test of the frozen D states

All energies in µHa per electron, one whole-chain jackknife SE. Use the same fully polarized triangular 128-electron states at $r_s=31$ as in the earlier matched grid. No fitting on new measurements. Both arms are fresh. Each repeat has twelve chains × 8,192 retained draws per twist per phase, for 1,179,648 configurations total. The [fluid guide](../grid/umbrella.md) visits nodes more often. The crystal samples pinned coordinates and restores translation symmetry with [bounded signed weights](../grid/bounded.md). The earlier guide reused a crystal estimate. It is excluded from this test.

| Sample | Fluid minus crystal | Largest block SE |
|---|---:|---:|
| 3 | −0.263 ± 0.208 | 0.204 |
| 4 | −0.132 ± 0.178 | 0.207 |
| 5 | −0.187 ± 0.211 | 0.212 |
| Twist 10 | −0.280 ± 0.165 | 0.166 |
| Twist 11 | −0.108 ± 0.161 | 0.170 |
| Equal twists | −0.194 ± 0.115 | 0.119 |

The absolute energies are **−30956.181 ± 0.093** for the fluid and **−30955.987 ± 0.069** for the crystal. The gap differs from the [earlier ordinary estimate](../grid/data/direct128r31TUVWXYZ.json) by +0.113 ± 0.142. The new data are consistent with the old data, with less than three SE of evidence on their own. All estimates are from our own sampling on a research cell. There is no matching packaged leaderboard instance or PR for this comparison. No verifier pair or entry changed.

The fluid gains 65.96 ± 0.80 of kinetic energy and loses 65.76 ± 0.79 of potential energy. Retaining the covariance gives a frozen gap slope of +2.134 ± 0.027 per unit $r_s$, compared with [the previous +2.135 ± 0.021](../grid/data/physics.json). The slope is far more reproducible than the sign of the contrast at 31. It describes fixed scaled-coordinate wavefunctions. Refitting can move the crossing.

First-star charge power $S(G)/N$ is 0.011756 ± 0.000014 in the fluid and 0.070007 ± 0.000061 in the crystal. The factor of six distinguishes these trial states. This comparison of two polarized families on one torus cannot locate thermodynamic melting or establish an intermediate phase.

## Checks on the samplers

* The kinetic residual is −1.57 ± 1.34 for the fluid and +1.10 ± 1.30 for the crystal. The most negative guide job gave −7.85 ± 2.91. All draws were retained.
* Changing the crystal shift proposal from conventional to bounded changes the projected estimate by +0.011 ± 0.040. The two estimators use the same pinned samples. The independent checks of scaled norm and centered numerator give +0.000022 ± 0.000030 and +0.00038 ± 0.00134. No relative normalization error was detected.
* Even minus odd starts give a gap shift of −0.139 ± 0.232. First minus second halves give +0.219 ± 0.241. One flag exceeds three SE in the per-job screening of energy, kinetic balance and Bragg power. In [crystal batch 5 twist 11](data/C5t11.json), first-half charge power exceeds the second by 0.000959 ± 0.000277. Its energy changes by −0.752 ± 0.448. The flag merits follow-up, especially for order measurements. [Replacing just that job with its first or second half](data/sensitivity.json) gives pooled gaps of −.131 ± .119 and −.257 ± .124. Dropping batch 5 entirely would give −.198 ± .137. These checks are correlated and post hoc. The primary estimate retains every job.
* [Periodic quadrature](data/controls.json) checks both weights against a signed analytic example, with errors below $2\times10^{-15}$. Removing the sign, guide correction or gradient cost gives visibly wrong answers. The historical U and V banks have different lengths. Combining only their shared block sizes avoids the original inconsistency detected during source review. A regression case covers the unequal lengths.

## Sharing Fourier amplitudes across densities

The frozen model D has 882 reciprocal-density amplitudes alongside local terms and backflow. Smooth uses [within-density averaging](../grid/shrink.py). Pool smooths the Smooth vectors across densities. Divide each vector by $\sqrt{r_s}$, take a linear fit in $r_s$, then multiply by $\sqrt{31}$. At 31 the weights are 0.4, 0.3, 0.2 and 0.1 for 30 through 33. Away omits 31 from the Fourier prediction, using 4/7, 2/7 and 1/7 on 30, 32 and 33. All variants keep the local and nodal parameters of D at 31.

The [historical U and V tests](data/gain128r31UV.json) and the [new independent samples](data/gain128r31345.json) use signed reweighting and an exact gradient cost for the amplitude change. Positive numbers are energy savings in µHa/e. The errors are paired within each run.

| Change | Old U,V fluid | New fluid | Old U,V crystal | New crystal |
|---|---:|---:|---:|---:|
| D to Smooth | .169 ± .007 | .164 ± .005 | .115 ± .007 | .109 ± .004 |
| Smooth to Pool | .126 ± .009 | .132 ± .005 | .113 ± .007 | .114 ± .004 |
| Smooth to Away | .085 ± .013 | .093 ± .008 | .090 ± .010 | .092 ± .006 |
| D to Pool | .295 ± .013 | .296 ± .009 | .227 ± .011 | .222 ± .006 |

The three fresh Pool gains over Smooth were .126, .132 and .137 for the fluid and .102, .125 and .114 for the crystal. The smallest fresh scalar weight fraction was .982, and the smallest signed fraction including projection was .624. The weakest delete-one-chain denominator retained .915 of the full mass. The gains in both phases are large relative to their paired errors. Even omitting the target Fourier fit helps at 31. This supports a shared trend in the useful coefficients and substantial noise in individual fits.

On the new banks, the estimated Pool energies are −30956.477 ± .094 and −30956.210 ± .069. The gap is −.267 ± .116, with largest block error .119. The older U,V gap for Pool was −.758 ± .210. The absolute comparisons are noisier than the gains. Sharing improves the fluid only .018 ± .007 more than it improves the crystal relative to Smooth. It has little leverage on the unresolved phase ordering.

## Fitting the projected energy

**The best candidate in these tests is Cross.** It uses the old T data for the kinetic metric and recomputes all 882 Fourier forces from three much larger historical batches W, X and Y with signed projected energies. This costs more training data than Smooth or Pool. Its hyperparameters were specified during the new experiment after seeing some absolute results in batch 3. Neither the historical Z holdout nor the fresh batches were used in the coefficient solve. The historical samples are from the same earlier study as the original D numbers.

[The off-diagonal force estimate](method.md) prices a step using products of forces from distinct batches. It discounts noise that would inflate a quadratic gain measured on the same data. The [fluid](data/stepG.json) and [crystal](data/stepC.json) fits retained .961 and .953 of their damped steps. Their predicted gains of .388 and .291 are model estimates. They omit terms in the exact curvature. The new [values-only Fourier kernel](values.cpp) agreed with the original implementation to below $2\times 10^{-14}$ on the metric samples.

| Paired gain | Fluid, Z | Fluid, fresh | Crystal, Z | Crystal, fresh |
|---|---:|---:|---:|---:|
| Cross vs D | .362 ± .016 | .372 ± .010 | .306 ± .013 | .279 ± .007 |
| Cross vs Smooth | .206 ± .015 | .207 ± .008 | .188 ± .012 | .171 ± .007 |
| Cross vs Pool | .081 ± .010 | .076 ± .006 | .067 ± .009 | .057 ± .006 |
| Cross vs full step | .0024 ± .0007 | .0020 ± .0004 | .0000 ± .0007 | .0014 ± .0004 |

The [Z holdout](data/crossZ.json) and [new guided samples](data/cross345.json) agree on the main improvements. Attributing the gains to shrinkage alone would be misleading. The improvement over the unshrunk update is tiny and inconclusive on the Z crystal. Most of the gain comes from the large projected fit. The smallest fresh scalar weight fraction was .986. The signed fractions including translation were at least .624. All chain deletions retained at least .915 of the signed mass.

On fresh draws the Cross gain over D is .373, .372 and .370 in the fluid and .257, .299 and .282 in the crystal for batches 3, 4 and 5 respectively. The changed-state **reweighted** energies are **−30956.553 ± .094** and **−30956.267 ± .070**. Their contrast is −.286 ± .117, with maximum block SE .120, or −.343 ± .167 and −.229 ± .164 at the two twists separately. Cross lowers the fluid .092 ± .012 more than the crystal relative to D. That paired change is much better determined than the sign of the final contrast.

Next sample [guide31GCross](../day/data/guide31GCross.json) and [guide31CCross](../day/data/guide31CCross.json) directly, as in the [handoff](handoff.md). The reweighting only changes scalar factors, so it cannot show that the nodes are optimal. Compare a nonredundant backflow change on matched fresh chains. For size extrapolation, test a third commensurate torus and inequivalent twists before interpreting a melting trend.

## Does the rule extrapolate?

The retrospective [U,V panel](data/panel.json) reuses both original twists and the original projection estimator. All entries below are **savings relative to Smooth**, separately for each size. The same linear regression is evaluated at each target. Away uses no Fourier coefficients fitted at the target, but still uses the local fit and basis there. The endpoint rules extrapolate. These are individual chain SEs and the comparisons share training inputs. Several 64 crystal arms have severe projection tails, with signed weight fraction down to .029. Interpret small gains there cautiously.

| N | $r_s$ | Pool fluid | Pool crystal | Away fluid | Away crystal |
|---:|---:|---:|---:|---:|---:|
|64|30|−0.003 ± 0.004|0.002 ± 0.005|−0.149 ± 0.012|−0.076 ± 0.018|
|64|31|0.073 ± 0.006|0.002 ± 0.004|0.078 ± 0.008|−0.009 ± 0.006|
|64|32|0.014 ± 0.004|0.013 ± 0.006|0.003 ± 0.005|0.006 ± 0.008|
|64|33|0.021 ± 0.002|0.015 ± 0.002|−0.020 ± 0.008|−0.026 ± 0.008|
|128|30|0.084 ± 0.005|0.047 ± 0.006|−0.303 ± 0.017|−0.253 ± 0.020|
|128|31|0.126 ± 0.009|0.113 ± 0.007|0.085 ± 0.013|0.090 ± 0.010|
|128|32|0.127 ± 0.010|0.140 ± 0.008|0.087 ± 0.015|0.124 ± 0.012|
|128|33|0.097 ± 0.005|0.036 ± 0.005|−0.207 ± 0.018|−0.301 ± 0.017|

At 128, including the target row in the line fit helps both families at all four densities. Leaving it out helps at both interior points but costs .21 to .30 at the edges. At 64 the gains are smaller and less consistent. Use pooling as a candidate generator, and retain a target-density fit and independent check at the boundaries.

[Serialized model checks](data/models.json) compare the change in amplitude derivatives and kinetic energy against direct Fourier products at two archived coordinates, using both phases, both twists and all three proposed changes. All twelve checks passed with errors below 1.1e-12. This is a pointwise diagnostic. Direct sampling of the changed models remains open.
