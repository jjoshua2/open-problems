# What changed when the polarized zeros were released

These are research estimates from our own sampling. Energies are µHa/e. Uncertainties are one standard error across independent chains, conditional on the chosen trial and fits. The controlled 3D estimate uses its own calibration sample. For 2D the first and repeat stages use separate random streams with the parameters frozen. Selection and finite-size errors require separate tests.

## A fluid beats the tested polarized crystal at 128/30

**The capped polarized gas wins in this cell.** The [independent confirmation](data/capFinal.json) used dispersed starts and a separate generator from the diagnostic restarts. Its equal-twist energy was −31909.474 ± .248 against −31906.786 ± .120 for the polarized crystal. That is a saving of **2.689 ± .276 µHa/e** by chains. [Time blocks](data/capBlocks.json) with nominal sizes from 64 to 512 give standard errors of .302–.336 for the same gain. Both trials received four main updates. Their training paths, densities and selected families differ. These results supersede the earlier gas comparison below for choosing a trial at 128/30.

| Final twist | Capped polarized gas | Polarized crystal | Saving |
|---|---:|---:|---:|
| 10 | −31909.481 ± .302 | −31906.873 ± .159 | 2.608 ± .341 |
| 11 | −31909.468 ± .394 | −31906.698 ± .180 | 2.770 ± .433 |

There are 16 independent chains per twist with 1350 warmup and 1792 saved HMC trajectories each. The minimum movement frequency is .765. The raw kinetic residual at 10 is +11.04 ± 5.51, with lag SE 6.66, and at 11 it is +6.23 ± 5.83. Regularized residuals are +1.39 ± 2.97 and −1.80 ± 3.09. Start and time differences stay below 1.4 SE. The energy autocorrelation factors are 1.95 and 1.89, influence variances 2374 and 2377, effective draws per second 72 and 82. Direct gas weights are unity. Runs took 203 and 185 seconds on this host, peak RSS under 270,000 KiB. The fresh result is .742 ± .433 higher than the earlier selected restart estimate. The two estimates have not been pooled.

A normalized winding singlet on this gas gives −31903.085 ± .252, **3.701 ± .279 above** the polarized crystal. Against the winding crystal its difference is −.374 ± .279. The new polarized gas has charge Bragg intensity .01157 ± .00009, far below .07235 ± .00036 in the crystal. This supports distinct trial orders. There is no matching capped study at 64 or 31–33 yet. No thermodynamic melting density or intermediate phase follows.

## The answer differs in the two cells

At BCC54, 27 up and 27 down, Gamma and zero momentum, $r_s=90$, the [independent CPU gradient calculation](data/oraclehold-repeat.json) gives **−8466.874 ± .304**. The original polarized-node singlet was −8450.9496 ± .5387. The original unrestricted two-sublattice state was −8462.9488 ± .2724. With independent historical errors the [three-way comparison](data/comparison.json) gives a gain of 15.925 ± .619, a remaining difference of −3.925 ± .408 and a fraction closed of 132.71 ± 4.20%. The joint error calculation reuses each reference in numerator and denominator. The fit improved the amplitude along with the nodes. Attributing the entire gain to removing zeros would confuse these effects. The [earlier controlled comparisons](../follow/README.md) include the cost of a shorter cusp correction, .0343 ± .0099, on another fit. The best energy trial retains a triplet cusp error.

For the triangular cells at $r_s=32$, use the [pooled table](data/final32.json). Each 128 row combines two disjoint jobs per state, with the delete-chain calculation stratified by job. P is the polarized crystal. W is an exact singlet on its spatial nodes, normalized at each configuration. S projects the two-sublattice determinant into a singlet before restoring translations. The winding in W toggles the second twist. Every row labels the **final** twist.

| N / twist | P | W | S | W minus P | S minus P |
|---|---:|---:|---:|---:|---:|
| 64 / 10 | −30071.483 ± .497 | −30064.167 ± .346 | −30063.305 ± .420 | 7.316 ± .605 | 8.177 ± .651 |
| 128 / 10 | −30059.188 ± .157 | −30056.286 ± .167 | −30053.104 ± .213 | 2.903 ± .229 | 6.085 ± .264 |
| 128 / 11 | −30059.690 ± .164 | −30055.811 ± .160 | −30053.091 ± .259 | 3.880 ± .229 | 6.599 ± .306 |
| 128 / equal | **−30059.439 ± .113** | **−30056.048 ± .115** | **−30053.097 ± .168** | **3.391 ± .017** | **6.342 ± .202** |

At equal twist weight the parent energy cancels exactly from W minus P. Only the normalized spin cost remains. It is nonnegative by the [spin metric identity](method.md). This argument says nothing about S. On [six noncoincident exchange paths](data/released2.json) the old or improved polarized parent crossed zero with minimum separation above .26 in scaled coordinates. Its normalized residual was below 4.3e−9. The corresponding S amplitude retained over .99 of the local flank scale. The spin-raising residual was below 1.5e−13. This tests particular paths, with independent local normalization for each state. It demonstrates node release, yet the tested stripes lost to W.

Compare three different baselines.

* Against the old archived P at −30052.065 ± .820, the pooled gains are 7.374 ± .828 for P, 3.983 ± .829 for W and 1.033 ± .837 for S. The last is unresolved.
* Against a **fresh direct rerun of old P** at −30051.425 ± .276, [the independent repeat alone](data/comparison3.json) gains 4.460 ± .317 for W and 2.001 ± .375 for S. A signed two-sided comparison gives 4.432 ± .159 for W on overlapping data. The paired precision belongs only to that difference.
* Against equally refitted P, both singlets lose. The historical comparison establishes an optimization gain. The matched result leaves no evidence that this particular release improves the best spin-pure energy.

## Is the fine density mesh doing useful work?

On [held-out P10](data/ablate_verifyP10.json), [P11](data/ablate_verifyP11.json), [S10](data/ablate_verifyS10.json) and [S11](data/ablate_verifyS11.json), removing the density terms alone at fixed nodes costs 4.80 ± .09 for P and 3.87 ± .08 for S in the equal-twist mean. Removing the local scalar adjustment costs 2.23 ± .04 and 12.99 ± .17. These finite changes interact.

A stronger control asks how much of the 882-coefficient fit fits back into the 95-coefficient interpolant. On training chains only, minimize the mean squared difference of gradients between the dense field and the interpolated field. Keep orbital, backflow and other local parameters fixed. The [normal equations](compress.py) project the dense score on the coarse scores. On disjoint direct chains, use the signed scalar identity to measure the actual cost of replacing the dense field. The [equal-weight costs](data/compressed.json) were 1.438 ± .048 for P and 1.305 ± .050 for S at 32, and 1.661 ± .058 for the second polarized gas fit at 30. This is sensitivity to one specific compression. A fully reoptimized coarse family could do better. The gas comparison has signed weight fractions around .95 and tails below 3. For the two crystals fractions range from .58 to .87 with maximum ratios reaching 152. Treat their last digits with caution. The 1.438 here and the older winding-correction gain are from different experiments.

## Kinetic warnings

* The older projected stripe warning failed to repeat across two HMC runs and MALA. The [combined signed residuals](data/equilibrium.json) at 10 and 11 are +1.23 ± 3.61 and −1.63 ± 3.73. At the final 32 fits the largest of the four pooled P/S signed or regularized residuals is 1.22 SE.
* A different, second-fit polarized trial at twist 11 had an anomalous short-pair flux. The [first sample](data/flux11.json) gave +7.03 ± 1.57 by chain, ±2.18 using lag correlations. The [fresh 131,072 draws](data/late.json) with randomized integration times and a separate generator give −1.53 ± 2.53 by chain, ±3.27 by lag. The signed residual on these new draws is −.88 ± 3.04 and the regularized pinned residual −.67 ± 1.44. [All 352,256 draws](data/kinBlocks.json) retain +3.85 ± 1.83 and +2.11 ± 1.04 for pair and regularized fluxes using lag errors. A fluctuation or slow common mode remains plausible. We have no demonstrated cause or energy correction.
* The [two-sided diagnostic](data/matchedFlux.json) drops the chains that trained the third fit in its held11 row. Mixture overlap is .993. On matched configurations, third minus second pair flux is −.172 ± .224, compared with a direct difference of −10.24. A 512-step block analysis gives ±.212 on the matched difference and ±3.84 on direct minus matched. These are pinned comparisons. Their energy column excludes translation projection. A shared implementation error could cancel in this comparison.
* In the 64 singlet gas at 30 a regularized residual of −15.11 ± 3.24 failed to recur. [Two fresh jobs](data/gasRepeat.json) give +2.69 ± 3.06 and energy −31876.49 ± .58, +1.97 ± 1.01 above the discovery run. That original energy remains visible in the scan. The gap to competing trials is much larger. The separate mesh64t11 polarized gas also flagged a large residual. Its independent rerun fixedGas11 gives +1.21 ± 3.90 regularized.
* The [mobility audit](data/mobility.json) checks sorted spatial coordinates and a translation-invariant Bragg magnitude. It detects the failed ferro11 and gasP64 starts even if particle labels change. These banks are excluded. The [wide-proposal repeat](data/final32.json) reuses coordinates, so it gives a sensitivity check only. The verifyS11 original maximum relative weight was 144, with fraction .64. The wider proposal brings the tail below 3 and changes the energy by .08 ± .17. Individual run diagnostics include start and time splits, maximum weight, variance, acceptance, autocorrelation, effective draws per second, elapsed seconds and peak KiB.

## The order signal tracks the imposed mode

[Phase measurements](orders.py) use spin labels ±1, signed translation weights and $S(q)/N=\langle|\sum_i s_i e^{iqx_i}|^2\rangle/N^2$. Charge uses all labels +1. The probes include the smallest cell wavevector, primitive reciprocal vectors $G_1/2$, $G_2/4$, $G_1/2+G_2/4$, the first Bragg star and a band $1\leq q r_s<2$. The fixed probes hold $qr_s$ constant between cell sizes. The physical wavevector in inverse bohr changes with density. No conclusion uses the winding-imposed minimum-wavevector peak as evidence.

The [disjoint-bond calculation](../release/phase.py) subtracts all self and shared-electron terms and then the disconnected mean for fixed balanced labels. The following numbers are N times that connected quantity. [Deleting one Fourier pair](axisdrop.py) from the kernel changes the observable only, with all coordinates and signed weights held fixed. The columns are strongly correlated.

| Parent at 32 | All modes | Exclude ±G₁/2 | Exclude ±G₂/4 |
|---|---:|---:|---:|
| [Stripe 64](data/axisdrop_nextS.json) | 5.560 ± .181 | .347 ± .048 | 5.424 ± .174 |
| [Stripe 128 / 10](data/axisdrop_testS10.json) | 10.921 ± .339 | .291 ± .034 | 10.802 ± .333 |
| [Stripe 128 / 11](data/axisdrop_testS11.json) | 11.106 ± .277 | .324 ± .040 | 10.969 ± .274 |
| [Period four 64](data/axisdrop_domainQ64.json) | 3.514 ± .164 | 3.445 ± .163 | .247 ± .056 |
| [Period four 128 / 10](data/axisdrop_domainR10.json) | 7.578 ± .210 | 7.505 ± .210 | .271 ± .029 |
| [Period four 128 / 11](data/axisdrop_domainR11.json) | 7.242 ± .294 | 7.154 ± .297 | .294 ± .043 |
| [Balanced gas 64](data/axisdrop_gasSB64.json) | .023 ± .041 | .033 ± .038 | .004 ± .040 |
| [Balanced gas 128 / 10](data/axisdrop_gasSB10.json) | −.010 ± .040 | .002 ± .039 | −.027 ± .038 |
| [Balanced gas 128 / 11](data/axisdrop_gasSB11.json) | −.018 ± .044 | −.015 ± .043 | −.018 ± .044 |

The growing part switches direction when the imposed pattern switches. The remaining signal is finite and distinguishable from the gas, with no resolved growth. For comparison the full stripe-star deletion at 128 gives .280 ± .031 and .310 ± .037. The [off-axis spin control](data/order_testS10.json) is .00688 at 128/10 while the imposed stripe is .179. Charge Bragg intensity in the stripe is .0934 at 64 and .0868/.0866 at 128. In the balanced gas it falls from .0212 to .0105/.0102. The free filled-orbital covariance gives N times the **unfiltered variance** near .89, compared with 1.72–1.74 in the interacting 128 balanced gas. A raw excess over exchange alone does not establish connected order. The 64 singlet shell has a tie. The radial disjoint bins in the stripe remain near .2 at the largest sampled separations. The gas bins approach zero. Only the global statistic has the connected subtraction, and four longitudinal spin components in a singlet average over all three scalar pairings. These observables cannot isolate a particular scalar bond order.

The period-four crystal with the third stripe coefficients gives [−30054.052 ± .326](data/paired_domainR10.json) and [−30055.003 ± .325](data/paired_domainR11.json), equal mean −30054.527 ± .230. This improves on the stripe by 1.43 ± .28 but still trails W by 1.52 ± .26. The twist-10 start and time splits are 2.91 and 2.15 SE. An independent repeat is warranted. The [paired translation rule](cosets.py) reaches signed weight fractions .73 and .72 here. For the longest domains it reached only .020 and .016. Their apparent signals are unreliable. No energy and independent order signature together clear the requested phase criterion.

[Endpoint interpolation](data/smoothCheck.json) uses the 31 chains to predict 32 from the 30 and 33 log densities, linear in square root of density parameter. It uses S, without division by N. For the independent 128 stripe repeats the spin-band observed minus predicted values are +.0021 ± .0061 and −.0052 ± .0086. The largest absolute standardized difference among all probes on either repeat is 2.29. Other 32 comparisons share data with the response fits. The middle-path remainder on the common gas proposal is tiny but sometimes resolved, for example [−.00000993 ± .00000280](data/smooth_g128S31t10.json) at 128/10. This check applies to smooth amplitude paths with frozen nodes.

## Near melting

The [direct scan](scan.md) compares crystal, polarized fluid, nested half-polarized and doubly occupied determinants, and normalized winding on both spatial orders. Both spin blocks of an unsaturated gas use nested inversion pairs, making the balanced gas a spin singlet and the 3:1 gas a highest-weight state. [Spin and orbital checks](data/gasChecks.json) include twists, translations, both wrap directions, independent kinetic traces, Ewald and signed raising. At 64 the singlet and the minority half-polarized shell are tied. At 128 both twists have positive gaps in these occupations. In the scan, the gas received only one fit on the interpolated mesh. Its large energy gaps alone cannot locate the transition.

At 30 the competition was closest. After an additional fluid update and then local updates of both competitors, the [pooled frozen trials](data/report30.json) give the following polarized results. These tests use new chains and independent repeats. Positive gaps favor the crystal.

| N | Fluid | Crystal | Gap at 10 | Gap at 11 | Equal gap |
|---|---:|---:|---:|---:|---:|
| 64 | −31921.165 ± .187 | −31920.678 ± .170 | −.290 ± .388 | −.684 ± .326 | −.487 ± .253 |
| 128 | −31904.188 ± .185 | −31906.786 ± .120 | 2.428 ± .283 | 2.767 ± .339 | 2.597 ± .221 |

At 128 the two estimates of the equal gap are 2.663 ± .352 and 2.543 ± .279. At 64 they are −.251 ± .408 and −.677 ± .318. [Run-level diagnostics](data/frontier.json) retain time and start warnings and a raw balance flag on echoGas64t10. Training counts were equal for the last step at 64. For the last step at 128 the selected counts were 9,216 per twist for the fluid and 9,568 for the crystal. The 128 crystal had one more earlier update. The 128 fluid comparison was selected from a continuing sequence of improvements. Trial error remains larger than the sampling precision.

The first-star charge values at 30 distinguish the spatial orders. In the fluid $S(G)/N$ falls from .02368 ± .00014 to .01147 ± .00006, close to inverse size. In the crystal it goes from .08466 ± .00042 to .07235 ± .00036. On the normalized winding singlets the equal fluid minus crystal gaps are 5.75 ± .26 and 5.09 ± .22. The selected 64 polarized advantage is below two standard errors. A two-size extrapolation across different shell structures and optimization histories is insufficient for a phase assignment.

### Which scaling equations worked?

The two scaled spiral lengths are .47616 and .31495. Multiplying the 64 winding cost by the squared ratio, 7/16, gives a useful scale. At 32 it predicts 3.322 for the 128 crystal at final twist 10, against 3.403 measured. The [signed residual](data/report30.json) is +.081 ± .057. In the polarized gas the residual is −.168 ± .049. Across 30–33 the crystal deviations are all positive and the gas deviations all negative. This is a descriptive test of the leading wavevector dependence. It is inaccurate at the precision needed for ranking.

The [density response](method.md) fits on shared samples at 32 and is scored directly at separate densities. At 128 the extra adjustment beyond square-root scaling saves .16 ± .01 for the polarized gas at 30 but costs .05 at 33. Its odd part between 31 and 33 is −.0555 ± .0024, much larger than the even part +.0072. For the half-polarized gas the odd part is −.1131 ± .0027. The in-sample linear residual-gradient predictions are −.0584 and −.1192. This supports checking stationarity before transporting changes in density. These are descriptive comparisons, with no independent errors on the training gradients. The frozen 64-to-128 pilot and its failures are documented in the [original transfer tests](README.md#what-transferred).

### A failure of the fourth fluid fit

At 128/30 a fourth fluid step had favorable training predictions at both twists. [One of 16 chains at 10](data/fourGas128t10.json) and [four at 11](data/fourGas128t11.json) changed on only 2–3% of steps. Reject both entire jobs for energy ranking. The valid field in those older sampler files only detects a completely stuck chain. The [mobility audit](data/mobility.json) separates low movement from zero movement. The [bank consistency audit](data/bankCheck.json) exactly reproduced one pinned energy and one pinned kinetic residual per chain on all 168 banks checked, including the failed ones.

Restarting with a step of .032 instead of .090 restored movement above 82% in **every** chain. Even so, initial populations still differed by 2583 ± 13 and 2600 ± 15 µHa/e after 1500 warmup steps. Those errors describe separation between selected groups of starts. The relative equilibrium mass is unknown. The [gate measurements](data/traps.json) isolate a direction worth controlling. The second angular block B contributes about +5.3 to log amplitude in the problematic population versus −9.8 in the other. This difference is comparable to the change in log-amplitude ratio between the preceding and fourth fits. Both populations have similar Bragg magnitudes. High mobility, derivative agreement and a familiar-looking Bragg signal can coexist with failure to mix.

The [smooth ceiling test](ceiling.py) replaces B by $C=B-\log(1+\exp(2(B+7.5)))/2$. For $h=1/(1+\exp(2(B+7.5)))$ its derivatives are $h\nabla B$ and $h\Delta B-2h(1-h)|\nabla B|^2$. The change is scalar and bounded above, with the original zeros intact. The empirical −7.5 depends on the gate offset and on this specific fit. Reusing the number on a different gate is unjustified.

The preceding 128 fluid fit passed a stress test. With the same selected initial configurations used for the fourth fit, the [10](data/prior10.json) and [11](data/prior11.json) start differences dropped to −.42 ± .70 and −.28 ± .92. Their energies were −31903.56 ± .66 and −31904.30 ± .53. This supports keeping the earlier pooled estimate. These selected restart checks add no weight to it.

Applying the [ceiling](data/capTest.json) to the fourth fit and restarting both populations at equal allocation gives **−31910.025 ± .511 at 10** and **−31910.407 ± .492 at 11**. The respective start splits were −.51 ± 1.11 and +.86 ± 1.26. Minimum per-chain movement exceeded 78%. The kinetic and regularized checks were all within 1.6 SE. The equal mean −31910.216 ± .355 is 3.43 ± .37 below the tested polarized crystal. The native cap agreed with an independent reconstruction from the uncapped scalar block on both sets of configurations to 2.3e−13 in log amplitude, 4.7e−15 in gradient and 1.0e−12 µHa/e in trace. The [10](data/test_capped10.json) and [11](data/test_capped11.json) full gradient differences gave kinetic errors below 4e−7 µHa/e. This is a different wavefunction. The difference from the third fit also includes the fourth update, so there is no isolated estimate of the energy gain from capping.
