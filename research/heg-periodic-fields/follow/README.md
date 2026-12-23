# BCC54 beyond the old gap, and faster sampling at 128

The [refined singlet](data/confirmed.json) gives **−8466.777 ± .175 µHa/e** at BCC54, $r_s=90$, final Gamma, zero total momentum. It beats both historical trials in this cell. Most of the second round's improvement came from additional **spin-independent density correlations**. The new scalar changes no additional nodes. This result concerns two historical variational references with unequal fitting budgets. It does not determine the ground-state spin or a leaderboard record.

[CPU handoff and next tests](HANDOFF.md) · [Derivation and sampler](method.md) · [Replay](replay.sh) · [Base parameters](../release/data/fits1.json) · [First correction](data/charge.json) · [Final correction, including the first](data/refine.json)

## Direct energy tests

All uncertainties are one Monte Carlo standard error. Gain is the [locked singlet](../winding/data/bccspin.json) −8450.950 ± .539 minus the new energy. Remaining is the new energy minus the [two-sublattice trial](../winding/data/movefX90.json) −8462.949 ± .272. Closure divides gain by their difference 11.999 ± .604. [Propagation](../release/run.py) uses the joint Jacobian with the repeated references in numerator and denominator, assuming independent chains and fixed fitted parameters. Negative remaining means the new energy is lower than the old target.

| State | E, µHa/e | Gain | Remaining | Closure, % |
|---|---:|---:|---:|---:|
| [Long confirmation](data/long3.json) of node release | −8457.273 ± .229 | 6.324 ± .585 | 5.676 ± .356 | 52.7 ± 3.1 |
| [Add 33 pair and 61 cubic density sums](data/summary.json) | −8466.450 ± .227 | 15.501 ± .585 | −3.501 ± .355 | 129.2 ± 3.7 |
| [Second step, initial two tests](data/final.json) | −8466.613 ± .258 | 15.663 ± .597 | −3.664 ± .375 | 130.5 ± 3.9 |
| [Same second step, all three tests](data/confirmed.json) | **−8466.777 ± .175** | 15.827 ± .567 | −3.828 ± .324 | 131.9 ± 3.6 |

* [Long A](../release/data/longA.json) and [C](../release/data/longC.json) used 32 chains in total with 3000 warmup and 1152 saves every six steps. The [fixed spin component](../release/data/longB.json) used the same coefficients and 16 chains. Singlet minus fixed was −.596 ± .368. Singlet kinetic balance −3.22 ± 1.33 is a warning even with small time and start differences. Signed weight ESS fraction .942, maximum relative weight 22.0.
* First fit trained on s2. On confirm, pair terms alone saved 8.49 ± .27 in the integrated-by-parts estimate and the full basis saved 9.08 ± .23. The surrogate had predicted 12.10. The [three](data/chargeA.json) [fresh](data/chargeB.json) [runs](data/chargeC.json) gave −8467.14 ± .42, −8465.38 ± .47 and −8466.67 ± .28. The first two differ by 2.79 combined SE. A has a maximum relative translation weight of 56.6 and ESS fraction .662. B has a 2.11 SE start contrast. All three enter the 48-chain ratio, including the outlier. The stratified SE is .213 and the overall delete-chain SE is .227. Kinetic balance −.56 ± 1.66.
* Second fit trained only on chargeA and predicted .617 further saving. Forward paired tests on B and C gave .220 ± .075 and .307 ± .046. [Fresh 556000](data/refined.json) and [557000](data/refined2.json) gave −8466.678 ± .339 and −8466.547 ± .400. Removing the step in reverse cost .319 ± .071 and .424 ± .075, with amplitude ESS fractions .970 and .969. These paired errors concern the small change alone. Absolute energies by themselves do not resolve the second step. The initial two-run direct gain against long A+C is **9.339 ± .345**.
* Initial refined sampling used 2 × 16 chains, 1350 warmup steps, 512 saves at stride six. Pinned energy variance fell from 1250 to 657 and 641 (µHa/e)². Energy autocorrelation factors were 2.34 and 2.02 saves. Signed weight fractions .952 and .957, maxima 4.93 and 3.02. Start and time differences below 1.4 SE. Combined kinetic balance +4.28 ± 2.68. Each direct JSON includes chain energies, color histograms, sign cancellation, acceptance, ESS/s, splits, variance, seconds and peak KiB.
* Refined2 alone had a +2.80 SE kinetic discrepancy. This prompted [one longer test](data/longRefine.json) with 3000 warmup steps and 16 × 1152 saves, seed 559000. E = −8466.923 ± .240, kinetic balance −.85 ± 1.96, start −.17 ± .52, time −.42 ± .64, energy autocorrelation 2.18 saves, 50 effective saves/s, weight ESS fraction .959, maximum relative weight 2.46, 168 s and peak RSS 316 MiB. **All three** refined runs contribute to the 48-chain estimate above, including the warning run. Kinetic balance +1.56 ± 1.66. Stratified SE .177. The pooled gain over the node-release confirmation is **9.504 ± .289**. Quoted errors condition on the decision to extend sampling.
* [Separate NumPy evaluations](verify.py) used 19 Euler nodes, independent density contractions, a different Ewald split and finite differences. Three points of both signs per [first](data/verifychargeB.json) and [second](data/verifyrefined.json) fit agree within .00047 µHa/e in local energy. The C++ and NumPy evaluations share the orbit index list. All long-chain estimates share the same native engine. An independent integrated-energy implementation is still desirable.

### Where did the extra energy come from?

[Transfer controls](data/controls.json) apply the first correction without refitting. On longB it saves 9.286 ± .207 with the same unprojected spatial parent. Applied to the older, separately optimized spin-dependent trial it saves only .325 ± .376. The fitted correction repairs a deficiency of this common envelope. There is no evidence that spin projection alone is worth 9 µHa/e.

A [direct fixed-Sz control](data/fixedRefine.json) at exactly the final parameters gave −8466.384 ± .273, kinetic balance −.74 ± 1.87, with no accepted random opposite-spin swaps. This parent explicitly pins each spin species to its own sublattice. The projected singlet uses the smaller, sign-checked primitive cell and has a **−.393 ± .325** difference from this control. That leaves the sign of the projection effect unresolved.

### A shorter cusp repair

[Build](build.sh) changes the gated backflow cutoff from 1.3 to .85 in scaled units, holding strength one and denominator scale eight. [Channel checks](data/checks.json) recover singlet and triplet slopes 45 and 22.5 within .000001. Without the patch the triplet slope is 45. The [forced short-pair check](data/verifyshortA.json) agrees within .00040 µHa/e locally. The patch can change nodes, so [bridge sampling](cusp_bridge.py) uses both states on both supports. It reuses translations where all separations exceed .85 and reevaluates the other 15% with common shifts. Neither bridge observed sign changes.

Two comparisons on the first density fit found costs [.0319 ± .0134](data/shortBridge.json) and [.0366 ± .0146](data/shortBridgeB.json), equal-weight mean **.0343 ± .0099**. Overlap exceeded .99997. The first bridge has a relative weight of 56.6, the second peaks below 2.65. The [earlier wider repair](../release/README.md) cost about .4 on a different parent. Keep the shorter map for cusp-sensitive observables. The recommended energy evaluator omits it and retains the triplet cusp error.

## 128 electrons at $r_s=32$

Keep the original 64-to-128 transfer and both final twists. Only the spin-label proposal changes. [One-to-one assignment](assign.py) enforces site occupancy before recoloring. [On common old twist-10 configurations](data/assign0.json) the estimated global acceptance rose from .039 to .443 and the accepted squared jump of the old distance from midpoint rose from 1.63 to 71.27. Partial refresh left more of the slow even mode behind. The direct runs use full refresh.

| Final twist | Redraw acceptance, old → new | Stripe autocorrelation in saves | Stripe ESS/s | Narrowest k span | New E, µHa/e |
|---|---:|---:|---:|---:|---:|
| [10](data/mix10.json) | .067 → .496 | 73.3 → 4.08 | .25 → 5.92 | 6 → 55 | [−30041.25 ± 1.64](data/hung10.json) |
| [11](data/mix11.json) | .087 → .463 | 84.1 → 4.39 | .24 → 5.39 | 6 → 54 | [−30038.50 ± 2.26](data/hung11.json) |

The old runs used 16 × 96 after 420 steps and the new 16 × 128 after 540, both stride five. The initial positive sequence estimate truncates at half a chain and can understate the old correlation. Between-chain estimates of stripe ESS/s rose from .25 to 7.51 and .23 to 8.80. Timing depends on CPU load. These are mixing rates for a pinned spin observable. Energy has its own autocorrelation of about three saves. The short 11 run has a **3.32 SE** energy difference between start groups.

[Longer 11 repeat](data/extended224_11.json), seed 571000, 1300 burn, 16 × 224 at stride five, gave −30036.48 ± 1.55 in 161 s. [Redraw acceptance](data/mix_extended224_11.json) .475, stripe autocorrelation 4.29 and energy start difference 3.96 ± 3.53. Kinetic balance +31.70 ± 10.63 and pinned balance +31.71 ± 9.99 remain concerning. The short 10 balance was also +29.90 ± 13.70. Treat absolute energies as exploratory. The new trial still trails the old crystal. The single-mode gain at 11 repeated at .64 ± .36.

## Which charge equation transfers?

The [single-mode equation](method.md) uses a measured parent width and no fitted energy coefficient. At BCC54 [it predicts](data/modes.json) −.08722 compared with a local tangent −.08866. On [long A and C](data/waves.json) it saved 5.10 ± .16 and 5.29 ± .16 µHa/e and gave pinned widths .03254 and .03217 against target .03236. The full 94-term state has width about .0346. Enforcing the exact asymptotic formula at finite q can overshoot. At 64/32 the Gaussian correction lost 1.04 ± .19 even though the width was close to target. The kinetic tangent saved only .093 ± .057. At 128 the first new runs gave estimated Gaussian gains 1.04 ± .49 and 1.27 ± .46 for 10 and 11. The calibrated coefficients differ by twist because the estimates of parent width came from earlier short chains. These are correlated-sampling estimates.

### A smoother 64-to-128 test

[Fit](radial.py) the same kinetic metric once on the original 64/32 T32 chain bank. Use the five [coefficients](data/radial.json) of a linear interpolant $c(q)$ at .5, 1, 1.5, 2 and 2.5, flat to the left and falling linearly to zero at 3. Sum over a half-plane with no additional shell degeneracy factor.

$$
u=\frac{\sqrt{r_s/32}}{N}\sum_{0<|q|<3}\frac{c(|q|)}{|q|^{3/2}}|\rho_q|^2 .
$$

This incorporates the 2D plasmon power with a fitted residual. [Held-out estimated gains](data/radialextended224_11.json) at 64 for 30, 31, 32 and 33 were .182 ± .074, .167 ± .073, .091 ± .046 and .127 ± .088. At 128 the identical coefficients gave **.681 ± .114** at 10 and **.506 ± .108** at 11, repeated at **.635 ± .089** at 11. Amplitude ESS fractions exceed .995. This transfer test is retrospective. I designed the form after seeing the single-mode failures and fitted the five coefficients without 128 data. Confirm directly and on unseen seeds before adopting. This is too small to change the phase conclusion.

## Melting diagnostic

The [translation-weighted measurements](data/orderextended224_11.json) resolve stripe intensity at the same scaled wavevector 1.90463. The [64 repeat](../release/data/observables.json) gives .176 ± .009. New 128 at 10 and longer 11 give .172 ± .007 and .178 ± .009. Their charge Bragg intensities fall from .0914 ± .0016 at 64 to .0836 ± .0013 and .0822 ± .0013. The connected disjoint spin quadrupole times N rises from 4.71 ± .31 to 10.01 ± .62 and 10.35 ± .78. But the relative variance of stripe intensity is .819 ± .066 and .801 ± .053, consistent with 4/5 from an isotropically rotated rigid axis. The intensity explains 87–88% of quadrupole variance on those same banks. This statistic shares Fourier modes with the stripe.

### Remove the shared modes

[Zero the three symmetry-related stripe wavevectors](no_m.py) in the quadrupole kernel alone. Keep the original spin-intensity measurement, positions, signed weights, disjoint-bond subtraction and time subsample. Recompute the free reference with the changed weights. [Results](data/noMextended224_11.json) show how much of the size trend depends on that choice.

| Run | N × connected disjoint, original | Excluding stripe star | N × full variance after exclusion | Free N × full variance after exclusion |
|---|---:|---:|---:|---:|
| 64 repeat | 4.71 ± .31 | .274 ± .058 | 1.600 ± .050 | .823 |
| 128/10 | 10.01 ± .62 | .254 ± .079 | 1.611 ± .074 | .852 |
| 128/11 short | 10.51 ± .60 | .451 ± .069 | 1.774 ± .068 | .856 |
| 128/11 longer | 10.35 ± .78 | .275 ± .064 | 1.578 ± .075 | .856 |

The outer disjoint alignment bin at 128/10 falls from .185 ± .010 to .0041 ± .0007. With the star removed, a complex slope fitted to the 64 repeat and held fixed at 128 explains only 1.68 ± .70% and 1.11 ± .87% of variance at 10 and longer 11. The test subtracts a fitted coefficient times the stripe intensity and compares centered variances. Errors condition on that coefficient. [Regression checks](data/validation.json) reproduce the original 64 statistic and test the radial derivatives.

**Interpretation.** The large increase on doubling N depends on a few stripe modes in this trial. Residual fluctuations exceed the free baseline for the full variance. That free value does not apply to the disjoint statistic. Removing the star also changes the real-space kernel and could remove a genuine coupled response. A useful next control is a smooth fixed-range bond kernel and a size sequence with an independently optimized fluid. These data do not establish an intermediate phase.
