## Kinetic balance and the energy test at $r_s=31$

**The Cross fluid energy offset did not repeat. The 64-electron Refit still has a tail-sampling warning.** These are research estimates in µHa/e, averaged equally over twists 10 and 11. Errors are delete-chain SEs conditional on the frozen states.

For the fluid in scaled coordinates put $q=|\nabla\log|\psi||^2$, $c=3N$, $K=10^6/(2Nr_s^2)$ and $B=T-Kq$. The [guide](../grid/umbrella.md) multiplies the direct density by $1+q/c$. Its normalization relative to the direct law is
$$
Z=1+\frac{\langle T\rangle-\langle B\rangle}{Kc}
  =1/\mathbb E_{\rm guide}[(1+q/c)^{-1}].
$$
The second expectation uses unweighted guide draws. Integration by parts gives $\langle B\rangle=0$. At a regular simple node, distance $d$, the direct density scales as $d^2$ while $B\sim-K/d^2$. Thus direct B and Z have divergent variance and largely duplicate the same tail diagnostic. Their empirical differences cannot support Gaussian significance claims. The [partition](control.md) uses direct weight $1-h$ and the reweighted guide for $h=q/(q+30N)$, removing that pole in both contributions.

| Frozen fluid | Direct B, descriptive | Guide B | Partition B | Direct minus guide E |
|---|---:|---:|---:|---:|
| [Cross 128, X0–2 and 11–12](data/control.json) | +6.92 | −2.34 ± 1.48 | +1.16 ± 1.47 | +.356 ± .129 |
| [Cross 128, X3–5 and 13–14](data/control.json) | +6.54 | −.32 ± 1.75 | +.51 ± 1.83 | +.003 ± .149 |
| [Refit 64, R0–1 and 21–22](data/refitGuide64r31s21_22x4096.json) | +7.69 | −4.35 ± 2.94 | −2.64 ± 2.11 | −.383 ± .215 |

On Cross the pilot energy discrepancy lay mostly in the smooth core (+.317 ± .112). The holdout core gave +.006 ± .128 and frozen kinetic controls moved the total discrepancy to −.001 ± .147. The direct X3 twist-11 B had an autocorrelation factor of 29.9 and one chain contributed 88% of its jackknife variance.

**A bounded countercheck.** [Refit 64](refitguide.md) gave direct and guide Z of 2.45425 and 2.46213. For $q>30N$ the raw counts were 53/393216 direct and 824/196608 guided. The direct-minus-guide B contribution from this region alone was +12.12, close to the full +12.05. After reweighting, the physical probability difference was $(−2.07±.49)\times10^{-4}$, maximum block SE $.52\times10^{-4}$. The indicator is bounded, but sparse clustered visits can still underestimate errors. One chain supplied 12 of 13 visits in R0 twist 11. Guide twist 10 gave B of −9.32 ± 3.83 with maximum block SE 4.75. Repeat with more independent starts and a second proposal, tracking tail entries and residence times. The energy difference had lag SE .251.

**Cross 128 fluid minus projected crystal.** [Direct X0–5](data/gap128r31X0X1X2X3X4X5.json) gave −.483 ± .078. [Guide 11–12](data/summary_guide11_12_crystalGuide0_1.json) gave −.746 ± .154 and [13–14](data/summary_guide13_14_crystalGuide0_1.json) gave −.466 ± .159. Both reuse [crystal guide](crystalguide.md) 0–1. The latter twist gaps were −.547 ± .222 and −.384 ± .229. The signs support a finite-cell fluid advantage. The two guided gaps are correlated, and this test cannot establish a melting boundary.

## A second direct sampler at both sizes

After seeing the 64/31 discrepancy we changed the proposal. [Mobile](mobile.md) keeps the target exactly proportional to $|\psi|^2$, with a tapered force in a reversible proposal and an extra symmetric Gaussian Metropolis move. The [original](refitguide.md) gradient guide samples a different law and corrects it by weights. Each new method uses two batches per twist of 12 × 4096. R0 and R1 have twice as many draws. The threshold $q>30N$ and frozen Refit models were unchanged. These are post-hoc checks.

| N | Method | $10^4 P(q>30N)$ | Entries / visits on direct chains | Longest run | E | B |
|---:|---|---:|---:|---:|---:|---:|
| [64](data/mobile64r31b0_1x4096.json) | Original | 1.35 ± .41 | 19 / 53 | 12 | −30968.883 ± .121 | +7.69 |
| 64 | Mobile | 2.95 ± .42 | 44 / 58 | 4 | −30968.845 ± .240 | −3.57 |
| 64 | Guide | 3.42 ± .26 | | | −30968.499 ± .178 | −4.35 ± 2.94 |
| [128](data/mobile128r31b0_1x4096.json) | Original | 1.68 ± .93 | 5 / 66 | 27 | −30956.387 ± .105 | +9.13 |
| 128 | Mobile | 2.59 ± .50 | 37 / 51 | 4 | −30956.476 ± .165 | +3.00 |
| 128 | [Guide](data/refitGuide128r31s21_22x4096.json) | 2.47 ± .26 | | | −30956.151 ± .152 | +3.40 ± 2.06 |

**At 128 the original 393,216 draws included just five entries.** On four shared cores Mobile saw 37 entries in 1,746 s versus five in 3,831 s, about 16 times the observed entry rate per second. This ratio has a very noisy denominator. Entry counts measure mobility, not independent samples. In the first two Mobile batches the bounded probability agreed with the guide at both sizes. Mobile minus original energy was +.038 ± .269 at 64 and −.089 ± .196 at 128. These estimates cannot exclude shifts comparable to the 128/31 Refit gap.

The separate 128 Refit partition gives E = −30956.363 ± .092 and B = +3.16 ± 1.74. Its time contrast in E is +.369 ± .153. Integration by parts is consistent with the partition at both sizes within two chain errors. This weakens the case for an evaluator error. Sparse visits, directional differences, time splits, and the marginal 128 balance still require care. Keep the guide for quantitative balance tests, Mobile for a direct check of support, and report both. Extend this test to the changed Flex determinants before assigning them the same accuracy.

### The independent 64-electron repeat missed its threshold

[Mobile 2–3](data/mobile64r31b2_3x4096.json) was specified [before the repeat](budget.md). The same model, two Metropolis kernels and start protocol gave **37 entries, 46 visits** in 196,608 draws, with maximum residence two. The two Mobile studies used eight different seeds and 96 distinct chains. The reference R0/R1 and guide are shared.

* Probability in parts per million was **234 ± 43** versus guide 342 ± 26. The difference was **−108 ± 51**, 2.13 chain errors, exceeding the two-error agreement threshold. Its maximum block SE was 50. At twists 10 and 11 the differences were −128 ± 51 and −87 ± 88. Mobile minus original was +99 ± 60. The Mobile start split was +163 ± 79 and time split +102 ± 75.
* Mobile E was −30969.137 ± .212 µHa/e. It differed from original by −.254 ± .243 and from guide by −.638 ± .277 (maximum block SE .310). Direct B was −1.62, descriptive only. The energy lag factors were 2.18–2.22, 133–166 effective draws per second, and the four jobs took 605 s at peak RSS 149,316 KiB.

The test weakens the apparent agreement of the pilot. There are still few events. The difference could come from either sampler or finite sampling. Do not select the lowest arm as a variational improvement. Next, repeat **both** proposals independently with longer warm-up, compare the same bounded thresholds at each twist and preselect the number of chains. Keep the original 128 test distinct. Its improved visits also need independent confirmation.

The [paired follow-up](tailpair.md) gives exact seeds and commands to run both arms on new chains with three times the earlier warm-up, at the two sizes above and on the altered Flex 128 determinant.
