# Conditional density refit moves the 128 trial gap toward the crystal

**The refitted crystal is lower by .679 ± .171 µHa/e** for 128 polarized electrons at $r_s=33$, equal final twists on a triangular torus. The largest block error is .182. Both independent batches and both starts have this sign. This compares two specific node families at one size. It does not locate melting or establish an intermediate phase. The original comparison on [long Shared chains](../long33/README.md) gave +.238 ± .160.

[Plan](plan.md) · [Full direct contrasts](direct.json) · [Validation](screen.json) · [Derivation](parts.md) · [Physics](parts.json) · [Replay](replay.md)

## Raw direct energies

All energies, balance estimates and gains are in µHa per electron. The errors below delete complete chains within each batch, phase and twist, recomputing each signed ratio. The last column shows the largest gap error across block widths 8 to 2048 cycles.

| Final twist | Fluid G | Crystal C | G minus C | Block |
|---|---:|---:|---:|---:|
| 10 | −29221.008 ± .159 | −29221.459 ± .142 | +.451 ± .213 | .236 |
| 11 | −29220.728 ± .197 | −29221.635 ± .183 | +.907 ± .269 | .255 |
| Both | −29220.868 ± .127 | −29221.547 ± .116 | +.679 ± .171 | .182 |

The batch gaps were +.657 and +.701. Deleting any single chain gives +.639 to +.749. Uniform starts give +.821 ± .274 and ordered starts +.537 ± .216. Their difference +.284 ± .349 is smaller than the earlier +.809 ± .299. The early minus late gap was −.085 ± .360. Only the equal-twist mean clears three maximum block errors.

## What is lower?

A direct comparison against separate, previously sampled Shared energies gives gains of **−.080 ± .173 G and +.361 ± .158 C**. Neither reaches three standard errors alone. The much more precise gains below use the same draws for both estimators. Pairing is justified by the invariant bounded scalar change, which preserves all nodes and the full signed translation projection. Do not attach the paired precision to the absolute energies.

| Shared minus Response | G | C |
|---|---:|---:|
| Raw paired local energies, new sampling | +.02046 ± .01655 | +.31152 ± .02984 |
| Gradient price, new sampling | +.03377 ± .00662 | +.30552 ± .02237 |
| Largest block error on price comparison | .0075 | .0187 |
| Gradient price, old validation batch 3 | +.05268 ± .01646 | +.35522 ± .04297 |
| Gradient price, old long validation | +.04449 ± .00892 | +.29014 ± .01618 |

Both pass the [declared price rule](plan.md). C also passes using raw paired energies. On new draws the price estimate for the increase in G minus C is **.27174 ± .02333**, against .29107 ± .03412 raw paired. The reweighted Shared gap on these same new draws is +.388 ± .175. Subtracting earlier independent absolute gaps would give a much noisier change.

## Why refit now?

The original Fourier step preceded all three angular corrections. Evaluate the signed covariance with the **fully dressed** Shared local energy, using two independent force banks and a third metric bank. Keep a separate model for each phase, with equal twist weights. Use the [earlier damped two-force estimator](../motion/refit.md). Cross-force quadratic scores before shrinkage were .185 ± .025 G and .395 ± .042 C. The fitted steps were .4623 and .6834 times the unshrunk directions. The finite samples used for the metric and steps limit these diagnostics.

For coordinates measured in $r_s$, set $K=10^6/(2Nr_s^2)$ and $F=\tanh(w^\top O-c)$ with 345 pair and 537 Bragg triangle terms. Use the [fluid](responseG.json) and [crystal](responseC.json) joint weights and offsets. The multiplier $\exp F$ commutes with translation projection, preserves antisymmetry, and bounds any **normalized physical** event probability ratio by $e^4$. Signed Monte Carlo weights still require diagnostics.

For $a$ the signed translation and guide weight under new sampling, use the difference
$$
\langle E_0\rangle_{a\exp(-2F)}
-\langle E_0+K|\nabla F|^2\rangle_a,
$$
where $E_0$ is the Shared local energy. Integration by parts gives equality in expectation to the raw difference with the new local energy in the second term. The validation screen uses the same two integrands under old sampling with the forward tilt. The direct sampler uses the original guide, a cheap scalar Fourier implementation for acceptance, and a different derivative implementation for local energies.

## Which correlations matter?

An [exploratory decomposition](parts.md) projects the bounded log gradient on all linear pair gradients with an independently fixed positive metric. It partitions the *same* joint price gain. It assigns −.0017 ± .0056 to the pair part and +.0355 ± .0051 to the complement in G. In C the contributions are +.0821 ± .0098 and +.2234 ± .0150. The calibration metric assigns 47% of the gradient norm squared to pairs in G and 37% in C, very different from the energy allocation. The signed test mixed costs are +.000058 and −.000166. Saturation changes the respective gradient norms squared by a small amount in this metric, with squared distance to the uncapped gradient .00000024 and .000046. This does not prove an isolated three-body trial would win.

**The crystal lowers its energy while reducing its density modulation.** The star power $S(G)/N$ falls by .003314 ± .000023 to .076621 ± .000114. In G it falls by .000090 ± .000002 to .012069 ± .000023. Distinct-label star triplet excess over the tilted same-mean-square-radius control decreases by .001376 ± .000010 in C and .0000093 ± .0000003 in G. The C excess remains .018322 ± .000049 compared to .000051 ± .000004 in G. At $(2G_1+G_2)/8$ the final powers are .0004153 ± .0000042 C and .0004111 ± .0000024 G. Minimum-$q$ powers are .0000875 ± .0000004 and .0000895 ± .0000004. The trial states remain sharply distinct near the star. All spins are parallel, so these data contain no independent spin-order signature.

## Controls and limits

Two independent jobs per twist and phase, each with 8 chains alternating uniform and ordered starts, 8192 burn and 8192 retained HMC plus random-walk cycles. Total 524,288 production observations. Four pinned CPU threads at nice 19. Reweighting validation retained at least .959 of each source ESS fraction. New G weights have ESS fraction .989–.990, unit mean sign and largest relative weight 1.37. C has .630–.661, mean sign .9920–.9955 and maximum 62.70. HMC acceptance is .469–.474 G and .502–.504 C. Energy influence variance ranges from 1176 to 1219 G and 1229 to 1338 C. Correlation lengths are 3.49–3.91 and 2.42–2.65 draws per effective observation. Effective observations per sampling and measurement second were about 11–13 and 14–16, excluding compilation, control runs and postprocessing.

Kinetic difference $B=T_{\rm Laplacian}-T_{\rm gradient}$ is +1.27 ± 3.34 in G and −1.71 ± 3.14 in C. C11 gives −5.75 ± 4.05, early minus late −9.18 ± 10.17, and uniform-start energy drift +.433 ± .499. The old −52 excursion did not recur. One G10 first-batch weak identity $\langle F(E_1-E_0-P)-P\rangle_1=0$ missed by −.003171 ± .000962 with maximum block error .000982. Its independent repeat gave +.000756 ± .001102. Retain this warning. Signed five-point stencils passed at all three widths for all 25 distinct maximum-influence rows in [batch 1](tails1.json) and [batch 2](tails2.json), checking both endpoint traces and gradients before averaging, the kinetic difference, sign product and price. No points removed.

The [initial attribution replay](initial.txt) failed because a split at index 8 of 16 blocks was applied to just two half-chain totals. Both forms now split at the midpoint. The original [file hashes](initial.sha256) are retained. This did not affect the trial, the signed sample rows or the energy reducer. See [commands and prior checks](replay.md).

Next compare the same density response at 64 and test $r_s=32$ independently. Use the size dependence of the increase in the trial gap as the primary test. A less constrained set of closed density triangles may help the fluid, where linear pairs contribute little to this step. Require independent matched optimization before any phase extrapolation.
