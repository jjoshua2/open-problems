# A repaired 26-electron state and a density rule for square cells

**Two results survived new sampling.** At 26 electrons and $r_s=50$, keeping the displacement term with a smooth cap saved **169.47 ± 5.60 µHa per electron** compared with removing it from the same neural trial. A separate density rule beat both earlier corrections on four new size-density combinations of plain Slater–Jastrow–backflow (SJB) trials. The same rule lost to both on the 26-electron neural state at 50.

These are internal estimates from CPU runs. The [compression warning](../HEG2D-hierarchy) still applies to the earlier uncapped states. No prior submission has been revalidated. The strongest candidate from this study for another measurement at 26/50 is [build_spectral](state26.py) with the original [neural weights](../bf2_frozen.npz). See [methods and replay](REPLAY.md).

![Paired energy savings for the density rule, grouped by when the cases were examined](comparison.png)

## A rule that needs no new fitted coefficients on the target

The [previous study](../HEG2D-hierarchy/RESPONSE.md) defined a softened pair potential $P=-\tau V_\ell$ and motion cost $Q=-L^2 D^T D/(2\tau)$. Both are log-amplitude terms. The earlier control was $P+Q$. Moving one coefficient up and the other down was effective on the eight earlier plain SJB samples. We chose the following empirical rule, where $r_s$ is in Bohr radii.

$$
p=1+r_s/20,\qquad A=pP+Q/p.
$$

This is equivalent to using $p\tau$ in both prefactors while retaining the old soft-core width $4\sqrt{\tau}$. The coordinate map of eight steps and the fixed six-scale displacement are unchanged. The correction needs no derivative of the displacement in the log amplitude. Its motion contribution is always nonpositive. The value 20 is a modeling choice guided by the development data. Each underlying plain SJB checkpoint was already optimized for its own system.

We fixed [the rule](law.py) and [the test](protocol.md) before evaluating four new cases. The sizes were known at 30 and the densities were known for 21 and 26. Only the combinations were new. Positive numbers save energy in µHa/e. The uncertainties are one estimated paired standard error.

| Electrons | rₛ | vs P + Q | vs previous spectral | vs starting SJB | Weight ESS | Energy R̂ |
|---:|---:|---:|---:|---:|---:|---:|
| 37 polarized | 10 | +24.82 ± 6.88 | +17.05 ± 4.17 | +45.95 ± 43.16 | 53% | 1.057 |
| 37 polarized | 20 | +11.03 ± 1.98 | +8.30 ± 1.36 | +24.01 ± 9.74 | 47% | 1.017 |
| 42 balanced | 10 | +7.00 ± 2.83 | +23.42 ± 2.16 | +35.33 ± 27.35 | 48% | 1.020 |
| 42 balanced | 20 | +12.83 ± 2.73 | +9.29 ± 1.87 | +49.12 ± 12.39 | 41% | 1.037 |

The gain over the starting SJB remains unresolved at 10. Each comparison to the earlier corrections benefits from using identical coordinates. The initial eight rows and all new contrasts appear in [prediction.json](prediction.json). No trial was retuned on these four cells.

**Stability checks.** All four primary differences stayed positive after leaving out any single chain, dividing chains into odd and even groups, and using just the first or last 40 draws. Some subsets have large errors. Split R̂ for the paired influence ranged from 1.006 to 1.018. Starting-energy R̂ reached 1.057, so slow mixing could still bias the results. No chain contributed more than 5.3% of the normalized weight. The [stability report](stability.json) includes each split. The [compression scan](compression.json) found no positive volume-adjusted ratio for the new formula in these twelve plain cases.

The alternative spin rule used $p=1+r_s/(15+5\zeta^2)$ with motion multiplier $p^{\zeta^2-2}$, where $\zeta=(N_\uparrow-N_\downarrow)/N$. It coincides with the primary rule for fully polarized systems. On 42 electrons it lost 5.16 ± 2.52 at 10 and gained 2.44 ± 1.48 at 20. Keep the simpler rule for now. The tests do not separate spin from size.

## Repairing the 26-electron neural state

The original positive contribution per electron is $W_i=w|F_i|^2/2$. For $v_i=\max(W_i-4,0)$ we use

$$
C(W_i)=W_i-v_i+v_i/\sqrt{1+(v_i/4)^2}.
$$

We kept all weights fixed. The zero control removed this log term and retained the determinant displacements. It received no compensating refit. Each trial used 32 independent starts, 16 uniform and 16 compressed by 0.14, with 3,000 warm-up moves and 240 stored draws per chain at stride 24. An opposite-spin swap was proposed every four moves. Results are per electron in µHa. Negative energies favor lower values.

| Directly sampled trial | Spread starts | Compressed starts | Combined | Energy R̂ |
|---|---:|---:|---:|---:|
| Capped | −19,803.29 ± 1.80 | −19,803.72 ± 2.00 | −19,803.51 ± 1.32 | 1.003 |
| Term removed | −19,639.34 ± 7.38 | −19,628.72 ± 8.01 | −19,634.03 ± 5.44 | 1.009 |

The capped start groups differed by 0.42 ± 2.69. Their mean lowest-mode density powers were 0.00129 and 0.00124. The spin diagnostic R̂ was 1.012 overall. The largest $W_i$ on the retained capped draws was 1.5314. The cap acts on much more crowded configurations, which we checked separately with Cartesian Hessians. The 169.47 improvement measures the value of retaining this term relative to deletion. It says nothing about any gain versus the original uncapped distribution.

**An optional tighter bound.** The sum $S=\sum_i C(W_i)$ is at most 208 for this system. Applying a second cap $S-v+v/\sqrt{1+v^2}$ with $v=\max(S-6.5,0)$ limits the entire contribution to 7.5. On the same samples its estimated cost was 0.05 ± 0.22. Lowering that threshold to 5.2 cost 2.94 ± 0.56. This is an exploratory sensitivity check. [repair.json](repair.json) also contains per-electron threshold comparisons. None of the finite tests proves complete mixing or stability.

## What happened at 50

The [extrapolation test](extrapolation.md) fixed $p=3.5$ after the plain-state study. All trials here use the neural checkpoint at $r_s=50$. Full-duration savings below compare each added correction against its own starting state. The two rows use different baseline energies.

| Baseline | P + Q | Spectral | Reciprocal | Reciprocal vs P + Q |
|---|---:|---:|---:|---:|
| Capped | +8.83 ± 0.88 | +10.07 ± 0.87 | +2.55 ± 1.08 | −6.28 ± 0.39 |
| Term removed | +50.22 ± 3.15 | +52.23 ± 3.19 | +31.28 ± 4.04 | −18.94 ± 1.38 |

The **spectral** formula uses $H=\nabla D$ and replaces the scalar multiplier of the motion cost by a bounded matrix function.

$$
A_{\rm spectral}=\frac53P-\frac{L^2}{2\tau}D^T f(H)D,
\qquad f(h)=\frac{(1/2+4h)^2}{1+16h^2}.
$$

The paired spectral estimate on the capped trial was −19,813.57 ± 1.48. Its gain was 9.91 ± 1.19 on spread starts and 10.20 ± 1.34 on compressed starts. The [split results](neural_split.json), [full and half duration estimates](cap_motion.json), [zero control](zero_motion.json) and [stress tests](stress26.json) preserve those checks. The reversal at 50 persists with the positive term removed. Density, architecture and training history still change together across studies.

## Direct sampling revealed a second failure mode

Our first sampler proposed 16 reversible moves of the capped baseline and then accepted the whole block with the spectral and coordinate corrections. The compressed group accepted just **one of 2,400 measurement blocks**. Discard the pooled estimate in [blocked.json](blocked.json). The first proposed blocks had log acceptance ratios ranging from −1,224 to −126. On the same twelve compressed initial points, expanding by the inverse of the original compression gave volume-adjusted log ratios of at least +5,429 under the full trial. The [change-of-variables bound](../HEG2D-hierarchy) applied to this injective expansion on its inner sub-box shows these starting points belong to a region of negligible probability. This time the sampler was stuck in an unfavorable region. [diagnose.json](diagnose.json) records both calculations.

A fresh 24-chain run added occasional uniform proposals with the exact full acceptance ratio. All twelve compressed starts accepted the very first one. No uniform proposal was accepted later, so this effectively restarted those chains. It does not demonstrate escape by local moves. Mean block acceptance during measurement was 77.5%. The [direct estimate](direct.json) was **−19,812.25 ± 2.81**, a saving of **8.75 ± 3.10** against the independent capped baseline. It agrees within uncertainty with the paired calculation. Energy R̂ was 1.027 and the two time halves were −19,809.77 and −19,814.74. This is a short corroborating run with residual mixing uncertainty. Do not combine it with the paired result as an official score.

## Next discriminating experiment

A [post hoc pilot fit](calibration.json) chose the multiplier using the first 16 chains and evaluated on the other 16. The grid spanned 1 through 4 in increments of 0.125. It maximized the estimated gain over P + Q minus one estimated error, requiring weight ESS at least 15% and no chain with 25% or more of the weight. At 50 it chose 1.125 for capped and 1.625 for the zero control. On the capped validation half it recovered 6.23 ± 0.56 over the fixed 3.5 multiplier, yet lost 1.26 ± 0.13 to spectral. This suggests sensitivity to the starting correlations. The design used prior results, so a new test is needed.

The most informative next comparison holds size, density, nodes and sampling method fixed while varying the strength of the starting Jastrow. Repeating at two densities would help distinguish a density effect from a change in correlations already supplied by the starting state.

All uncertainties are one estimated standard error. For paired changes we use the larger of chain-deletion jackknife and block errors on the influence function. Direct errors use the largest block estimate through full chains. R̂ is the larger of rank-normalized and folded split statistics. Weight ESS omits autocorrelation. Selection, finite-chain bias and unvisited regions are outside these error bars.
