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
