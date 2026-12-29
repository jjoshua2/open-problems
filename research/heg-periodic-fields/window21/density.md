# Additional test at the same square point

Frozen before these refits. The angular fit on the frozen 21/30 rounds parent predicts only about 0.12 µHa/e on its training split. Test whether the remaining error is in correlations tied to the finite cell, in short-range correlations, or in insufficient training. Keep the angular held-out tests independent.

For the square, write $L^2=\pi N$ in $r_s$ units. The triangular spacing satisfies $a^2=2\pi/\sqrt3$. The first Bragg radius $4\pi/(\sqrt3a)$ corresponds to squared shell index $2N/\sqrt3=24.25$. For the polarized free gas, $k_F=2$ in these units and $2k_F$ corresponds to $4N/\pi=26.74$. Neither identity predicts an energy benefit. Choose four complete square shells 17, 20, 25, 26 along the rising edge and around these scales. Include both inequivalent kinds of squared length 25. Omit the redundant negative of each reciprocal vector. None of these shells is in the existing four long-wave terms.

For each round $r$ let $A_k=N^{-1}\sum_i\exp(ik\cdot z_i)$ and $Q_s=\operatorname{mean}_{k\in s}|A_k|^2$ for each shell. Add
$$U_r=N\sum_{s,p=1,2,3} f_{rsp} Q_s^p,$$
$$\delta z_{ri}=-\sum_s\sum_{p=0}^2 m_{rsp} Q_s^p\operatorname{mean}_{k\in s}
 \frac{2k}{|k|^2}\operatorname{Im}[e^{ik\cdot z_i}A_k^*].$$
The displacement in brackets with the minus sign is $N\nabla_i Q_s/|k|^2$ on the shell. Include $U$ on the final coordinates too. The 84 new coefficients retain the polarized plane-wave orbitals and all translations. They can move spatial nodes. This uses the existing rounds order function with a new choice of vectors. No crystal ramp, fixed site positions or symmetry breaking field. Test zero-extension parity and nonzero derivatives.

Use independent Newton trajectories for the refit control, the density version and a separate closer-neighbour fit restoring the two missing splines. Optionally try the combination and another round. Start with 60 iterations on 2048 walkers per arm, 15% short-time curvature and the same short displacement constraints. The refits share starting walkers from the earlier training split. Preserve both the frozen parent and equal-step refit. Compare the new states on new trajectories, with a two-sided bridge for different nodes. Report time too. Confirm only a frozen selection with fresh seeds. Test high density and compression before launch of a full research pair.

## First fit checks and warning

The five-point kinetic trace for the matched refit missed .05 by .00049 µHa/e on the closest-to-node pilot point. Its separate log-Hessian check agreed to .0000181. For the star trial, logarithmic AD on the wrapped copy of the same point missed .0001 with a worst absolute difference of .000296. The scaled squared-gradient term there was over 36 million µHa/e. Keep those failures. Differentiating signed $\psi/\psi(x_0)$ directly twice in forward mode avoids the final subtraction in the log formula. This agreed within .000064 for star. Apply the signed test to every arm and keep the logarithmic check too. The transition and near-node probes are in [refits.sh](refits.sh), [stencil.py](stencil.py) and [signed21.py](signed21.py).

The finer basis lowers the central spread in training but has dangerous rare behavior. One pair at distance .09744 in scaled units accounts for .663 of all centered squared energy influence on direct fine draws. On that exact configuration local energies are −6822 for fine and −32508 for refit. The combined model reverses the sign of 23 of 64 compressed paths relative to distance .9 by distance .00625. The original, refit and star arms have zero reversals on these paths. See [the cross evaluations](data/near.json). A sign reversal alone need not be unphysical. Here the extreme kinetic fluctuations, poor contact extrapolation and negligible case for an energy benefit argue against promoting the unrestricted finer model. Keep all draws in comparisons.

## Constrained follow-up, set before fitting

Retain the four stars in the following arms. Add a gradient guide .5 and a penalty .3 on log-amplitude changes at compressed configurations to all three training runs. Use the same 60 updates on 2,048 walkers. `restrained` has the original radial span. `regular` has all the extra splines. In `annular`, replace the two extra splines by one. With $B$ the unit cubic B-spline, the existing smooth cutoff suppressed here and $t=2r$,
$$D(t)= B(t-1)+B(t+1)-\tfrac12 B(t).$$
Because $B(0)=2/3$ and $B(1)=1/6$, both value and slope of $D$ vanish at contact. The extension can still change the linear part of the relative backflow through other neighbours. The cusp test is essential. Expand the constrained coefficient into the full basis in every axis of the vector and matrix moves and in every scalar quadratic. An off-diagonal entry in a packed symmetric quadratic gets the factor of two from expanding a square. Map force rows back by the transpose. [tied.py](tied.py) applies the constraint only during training. Store ordinary expanded arrays and use the identical evaluator. Check the pullback and finite derivatives before training.

Measure all three under the same protocol, inspect compression and compare to the ordinary trained star state. Select a simple safe state if the gain is unresolved. Use the [two controls](angle.md) on the held-out paths. Require fresh independent comparisons of an actual candidate. No tests on different spins or sizes count here.

## Results from the first constrained fits

After the penalty and guide, [compression](data/nearTied.json) found zero sign changes on 64 lines down to .0001953125 for all three arms. The median extrapolated slope after dividing out the Pauli zero was within .00006 of $r_s/3=10$. This alone does not ensure a useful trial. In the annular model, the variance of the energy influence in the guided run was 2,522 (µHa/e)², versus 1,045 for star. The largest absolute extrapolated slope error was .154 for regular. In regular the median local energy on compressed paths at .1 was about −33,000 with a very wide range. These are extrapolations conditional on the paths, with kinetic cancellation at the smallest separations. The compression paths start on the parent. They can miss other sign pockets.

The [signed two-sided comparison](angle.md) at equal weights for direct and guided independent paths gave the following selection results against star. Units are µHa/e. Rows share the two star banks.

| Addition to star | Signed gain | Chain SE | Largest block SE | Raw gain | Raw SE |
|---|---:|---:|---:|---:|---:|
| Compressed-pair penalty and guide, restrained | .00153 | .00338 | .00356 | .00102 | .02225 |
| Same and one tied function, annular | .01414 | .03146 | .03078 | −.09857 | .14141 |
| Same and both short splines, regular | .19175 | .02063 | .02163 | .21988 | .10557 |

[Regular ordinary](data/starregularbr0angle.json) saved .20912 ± .03926 and [regular guided](data/starregularbr1angle.json) .17438 ± .01268. Both are eligible for a longer test of these exact parameters. The screened model has 1,076 stored trainable slots including inactive and fixed directions. [Independent gradient and kinetic checks](data/regularsigned.json) passed. The training change combines guide and penalty. This design cannot attribute their effects separately.

## Confirmation plan

Freeze star (`d2c85b4d4c0d672e631fdacb5a6729e2397dafe4d1b7d86ed141d14c913eba92`) and regular (`b1cad8b212d44291bac724fddfb83aeaf2f6eb7f5cceee78325111fadb251970`). Compare to the parent and to refit. Use only new draws 2 and 3 for this check, 64 chains of 2,048 after 2,048 per run. Report the ordinary and guided effects and the equal average, with no change to the signed control. Check training variability in new star, refit, restrained and regular trajectories with the same procedure and distinct seeds. Compare added radial resolution against the matched restrained control directly. Prefer the simpler model if the new gain fails the three-error condition or close-pair behavior undermines it. Do not choose by noisy absolute estimates. The same checkpoint must pass separate fresh verification before any entry.

## New draws with the frozen parameters

The two laws use different starts, chains and seeds. The primary estimate is the equal mean of the signed ordinary and guided results. Values below are savings in µHa/e, with delete-chain errors. In each law the largest block error comes from blocks up to 1,024. The last column maximizes after pooling by block length.

| Step | Ordinary | Guided | Mean | Block SE |
|---|---:|---:|---:|---:|
| Rounds to star | .2568 ± .0193 | .2607 ± .0088 | .2587 ± .0106 | .0109 |
| Refit to star | .0546 ± .0058 | .0630 ± .0040 | .0588 ± .0035 | .0035 |
| Star to regular | .2066 ± .0289 | .1703 ± .0099 | .1885 ± .0153 | .0159 |
| Rounds to regular | .4367 ± .0304 | .4281 ± .0102 | .4324 ± .0160 | .0167 |

These changes are correlated. [Independent reduction](reduce21.py) of the stored chain sums first multiplies each total by the other law's matching mass. The chain counts cancel. It deletes the same chain everywhere its bank enters the sum, then adds the jackknife variances of **distinct** banks. The energy difference going through star minus the direct rounds to regular difference was .01478 ± .01427. For the two steps starting at refit the sum is .24726 ± .01545. The [original screen](data/audit-screen.json) had a closure difference .00576 ± .01645 around refit and star.

The [raw gain](data/audit-confirm.json) of regular over rounds was .264 ± .076, with a signed cross term −.168 ± .081 whose expectation vanishes. For regular over star the analogous figures were .026 ± .069 and −.163 ± .074. The two residuals share the regular sample. This is a caution. A single point accounts for .823 of the ordinary two-law squared influence for the latter signed gain, versus .026 in the guided sample. Removing any whole chain changes that averaged gain by at most .0126. Both gains stay resolved on the guide alone. The largest lag error for the combined gain was .01684. Bridge weight ESS fractions were at least .966. No trimming. The [direct regular](data/regulardraw2.json) and [guided regular](data/regulardraw3.json) samples gave absolute energies −32062.724 ± .139 and −32062.773 ± .098. Kinetic residuals were −24.64 ± 17.50 and −9.53 ± 6.43 respectively. The direct kinetic variance at a simple node need not be finite. Check the verifier independently of these paired gains.

Sampling and cross evaluation took 65.7 minutes, peak RSS 341,240 KiB. The 1,048,576 draws are counted once. New training runs test seed sensitivity conditional on the fixed initial walkers. Fresh research and upstream seeds are respectively 9122911/12 and 9122921/22. No rerolls for statistical failures.

## Training repeat and tail decision

The [replicate](data/audit-repeat.json) with new training seeds and the same initial walkers, guide and wall gives a signed gain of .21358 ± .00817 over restrained, largest block error .00797. Ordinary and guided gains were .20757 ± .01266 and .21959 ± .01033. Compare the initial training's matched gain of .19023 ± .02129, obtained by subtracting the two star contrasts with common deletions. The new raw contrast was .0299 ± .0824, with another negative cross term −.1837 ± .0858. Treat the signed effect cautiously. The [second star](pole.md) failed a local derivative threshold and was excluded, so this repeats only the radial result.

The [two full research runs](data/pairregular/summary.json) of regular passed. **Both error bars are flagged unreliable.** Report the two centers −32062.886 and −32062.974 µHa/e and combined center −32062.923. Hill estimates 1.33 and 1.13. The second log-amplitude R-hat was 1.01038. Neither sampler hit the warm-up cap and all physics gates passed. The kinetic checks differed by 1.69 and .005 reported errors. 93.4 minutes, 4.70 core hours, peak 2.23 GB. Do not use the nominal combined error to rank or claim a record. No reroll.

[Native cross-check](data/directTails.json) used the identical verifier tail code on independent direct samples, split into complete chains of 65,536 draws per panel. This is retrospective. The four regular panels across two independent fits had Hill values 1.24–1.30. Of each panel's 65 largest deviations, 53–63 had minimum distance below .6 in scaled units. Only 3–6 had squared log gradient per particle above 30. Annular was also poor at 1.05. The three star panels scored 2.50, 2.52, 2.81 and the four rounds panels 2.35–2.59. This diagnostic at two finite tail fractions cannot establish an asymptotic exponent. Absolute energies need better close-pair control even with good signed gains and essentially correct coalescence slopes.

Return to the frozen **star** checkpoint with no short splines. Use fresh seeds 9122931 and 9122932 for its full research pair, then 9122941 and 9122942 for a local upstream rehearsal if qualified with usable errors. Same worker settings within each pair. No submission of regular. A different checkpoint needs its own measurement.
