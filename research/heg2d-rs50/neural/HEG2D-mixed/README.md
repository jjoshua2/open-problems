# Predicting the cost of moving an electron gas

**A three-step calculation predicted all four changes within 0.56 µHa per electron on an unseen spin split.** The empirical 4/3 law worked well from 5 to 40 on plain square cells. At 1 the new evidence favors a crossover. The simpler reciprocal correction gave a particularly promising independent result on 21 polarized electrons at 40. The [old compression warning](../HEG2D-hierarchy) still applies. All results here are internal CPU calculations. No verifier score, submission or upstream change.

[Derivations and literature](THEORY.md) · [Replay, methods and limitations](REPLAY.md) · [Previous study](../HEG2D-response)

## Predictions made before sampling

Use the old spectral amplitude shape and move the **whole** wavefunction. Write $E_{ij}$ for the energy at $d=(1+i)/2$, $b=(1+j)/2$. In µHa/e, positive savings are $M=E_{00}-E_{10}$, $A=E_{00}-E_{01}$, $I=E_{10}+E_{01}-E_{11}-E_{00}$ and $G=M+A+I=E_{00}-E_{11}$. These differences compare four steps to eight. They do not compare to the untouched trial.

[Commit 6c4287d](https://github.com/jjoshua2/open-problems/commit/6c4287d2bde370c24bbb605c22cdee677296ef13) fixed [the forecasts](predictions.json), [protocol](protocol.md), seeds and checkpoints. The primary model regresses $M/I_*$ and $A/I_*$ separately on $1,\sqrt{10/r_s}$ within each spin class on 14 old plain cases, with $I_*=150(10/r_s)^{4/3}$. No new energy or observable enters these forecasts. The 40, 5 and 1 starting states were already optimized per cell by [patunz](https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e/checkpoints). There was no checkpoint at 15. [setup.py](setup.py) averaged fractional parameters at 10 and 20, preserving the starting radial cusp. These two trials are synthetic.

| N and density | M predicted → measured | A predicted → measured | I predicted → measured | G predicted → measured |
|---|---:|---:|---:|---:|
| 21/40 | −7.98 → −14.78 ± 0.73 | −12.73 → −4.57 ± 1.07 | 23.62 → 23.96 ± 0.30 | 2.92 → 4.61 ± 1.40 |
| 42/5 | −33.8 → −86.6 ± 46.6 | −280.2 → −198.5 ± 36.6 | 378.0 → 364.1 ± 12.9 | 64.0 → 79.0 ± 71.8 |
| 42/1 | −1782 → −3139 ± 2053 | −2243 → −657 ± 177 | 3232 → 2817 ± 231 | −794 → −979 ± 1976 |
| 21/15 | −37.1 → −24.6 ± 6.2 | −45.6 → −53.4 ± 3.4 | 87.36 → 88.94 ± 1.89 | 4.70 → 10.90 ± 7.32 |
| 26/15 balanced | 5.99 → −7.48 ± 5.99 | −66.2 → −70.2 ± 4.3 | 87.36 → 87.77 ± 1.74 | 27.18 → 10.14 ± 8.23 |

[All-chain results](new.json) agree on the sign of G in five cases, but only 21/40 resolves the sign at two estimated standard errors. The individually wrong costs can cancel. The 42/5 prediction has the wrong sign on the validation half alone. At 42/1 both halves give highly uncertain changes. Treat this as evidence against relying on apparent decision accuracy.

### What predicts the 4/3 slope?

After scaling out $r_s$, the linear kinetic coefficient carries $r_s^{-3/2}$, the quadratic term $r_s^{-1}$ and the amplitude inside the sampling weights $\sqrt{r_s}$. The Coulomb shift enters the interaction through changes in those weights. At 26/15 the linear term contributes +58.88, potential reweighting +43.96 and the log-Jacobian gradient −20.35 to I = 87.77. The [full split](THEORY.md) is exact for the archived estimator. Holding the fractional state fixed gives a local exponent of **1.157 ± 0.032** here. Changing the soft core accounts for −0.021 of this slope. State dependence matters. We have no first-principles derivation of 4/3.

With $x=10/r_s$, a [locked alternative](forecast.py) was

$$
I_{\mathrm{cross}}=253.198\,x^{3/2}/(1+0.694804\sqrt{x}).
$$

Its effective exponent passes 4/3 near 19.3. The [retrospective density holdouts](holdouts.json) gave mean absolute fractional errors of 19.5%, 2.22% and 12.9% for powers 1, 4/3 and 3/2 with fitted normalizations. A fitted power gave 1.77% and this crossover 2.01%. The old data alone do not select the crossover.

**At 42/1** these models separate. Crossover predicts 2504, fitted power 3084 and rounded 4/3 predicts 3232. After seeing the noisy first result, we derived a [mapped-base Laplacian estimator](THEORY.md) that cancels a squared nodal gradient analytically. On the same draws it gave 2495 ± 145. We [locked that estimator](https://github.com/jjoshua2/open-problems/commit/7e7883493a78b31bd0c926839d4bac4fcf8d8cd7) as primary for a new seed.

| 42/1 seed | Original I | Mapped Laplacian I | Mapped Laplacian G |
|---|---:|---:|---:|
| 913200, estimator development | 2817 ± 231 | 2495 ± 145 | −2027 ± 825 |
| 923200, [repeat](confirm.json) | 2943 ± 606 | **2756 ± 187** | −1985 ± 1028 |

The repeat was closer to the crossover than either power. Its time halves were 3021 ± 291 and 2487 ± 196. The crossover has only one tested cell at this extreme. Two estimators on the same chain are correlated. The second estimator was noisier at 15 and 40. Keep the unchanged trial available.

## An inexpensive alternative to predicting two small residuals from density

The map integrand has form $c_j+b m_j+b^2 k_j$ after j steps. The log weight is $l_j+2bF$ with F fixed at the input. Let $\Delta$ denote a forward difference in j. For $z=l,c,m$, use

$$
\widehat z_j=z_0+j\Delta z_0+\binom{j}{2}\Delta^2 z_0+\binom{j}{3}\Delta^3 z_0.
$$

Here $l_0=m_0=0$, $c_0$ is the starting energy. Extrapolate $k_j$ quadratically from 1,2,3. Evaluate the four ratios at j=4,8. This is a fixed algorithm using target positions, gradients and three map steps. It has no fit to those energies. It is a numerical approximation to an estimator, not an upper bound on energy. Never use it as the final trial score.

[Commit da9c48b](https://github.com/jjoshua2/open-problems/commit/da9c48b6f0bc03ff2e1915670138e831e88fd029) fixed this test after [two steps](early.json) proved insufficient. We kept the synthetic balanced 26/15 parameters, changed only occupations to 21 up and 5 down, and drew fresh chains. This is a spin and shell intervention at fixed N. [cubic.py](cubic.py) writes the forecast before computing the late steps.

| 26/15, 21 up and 5 down | M | A | I | G |
|---|---:|---:|---:|---:|
| Three-step estimate | −5.36 | −64.46 | 86.50 | 16.67 |
| Eight-step calculation | −5.92 ± 4.66 | −64.46 ± 4.16 | 86.64 ± 1.75 | 16.27 ± 7.62 |
| Paired numerical error | +0.555 | −0.004 | −0.148 | +0.403 |

The zero-target prediction for I was 87.36. On independent chain halves the three-step pilot gave G = 14.93 ± 9.91 and full validation 17.47 ± 11.71. A 5.4 CPU-second early calculation versus 9.1 for the reference implementation includes feature construction. The full code also computes a midpoint and validation checks. This is not a general speed benchmark. The [other five tests](cubic.json) reuse development data. Absolute G errors were 0.08 at 21/40, 0.41 on each 15, 2.51 at 42/5 and **58.0 at 42/1**. The method is unreliable for precision work at high density.

### Decisions and failures

[decision.py](decision.py) uses second-half estimates as observations. Its two-duration oracle is selected on those estimates and has a favorable noise bias. Mean regret is the observed saving forfeited versus the better arm. The normalized model inputs are density alone, separate spin lines, then an added $26/N$ term. N and spin are confounded here. The last model is rank deficient with just two training sizes and uses a minimum-norm solution.

| Whole size left out, 14 old cells | M MAE | A MAE | G MAE | Wrong duration | Mean regret |
|---|---:|---:|---:|---:|---:|
| Density | 49.8 | 22.3 | 32.7 | 5 | 13.14 |
| Spin | 30.4 | 39.1 | 32.8 | 5 | 13.14 |
| Spin and size | 19.0 | 50.3 | 35.5 | 3 | 11.34 |
| Always eight | — | — | — | 4 | 5.03 |
| Always four | — | — | — | 10 | 18.89 |
| First-half sign | — | — | — | 6 | 6.32 |

Training only on 21 and 26 and testing on all six 37 and 42 cases gave spin-model MAEs of 25.1, 20.4, 2.7 and 17.9 for M, A, I and G. It chose eight every time. [The full table](holdouts.json) includes whole-density folds, residuals and lost energy by cell. The [broader oracle](policies.json) includes doing nothing, four and eight spectral, reciprocal, no outer term and two pilot response variants. On the 14 older samples mean regrets were 58.37 for unchanged, 39.61 for four, 25.76 for eight, 7.22 for reciprocal, 3.61 for two features and 2.55 for constrained response. A pilot stop rule subtracting one SE cost 12.62. None of these orderings is reliable on the new 42/1 case. Including the baseline in the candidate set does not guarantee choosing it.

## Independent energy checks

- **21/40 polarized.** The fixed reciprocal shape $3P+Q/3$ saved 20.85 ± 3.39 on the initial sample and **27.60 ± 4.68** on [seed 923000](plain40.json) relative to the unchanged checkpoint. Its repeat advantage over eight-step spectral was 12.93 ± 1.18. All leave-one-chain-out gains over the baseline were between 25.65 and 29.34. This repeat followed selection of the cell. The estimated energy was −24488.33 ± 6.52 against a listed SJB energy of −24462.73 ± 0.16. [Research adapter](candidate40.py).
- **26/50 balanced, capped neural state.** The [new bridge](third.json) saved **5.60 ± 1.43** versus repaired eight-step spectral. The shape at fixed 16 steps accounted for 1.04 ± 0.22. The independent repeat supports the previous 5.21 ± 1.42 estimate. The latest long energy was −19813.79 ± 2.81 against a listed SJ reference of −19659 ± 4. All 12 compressed and 10 of 12 spread starts took the first uniform refresh. No later refresh succeeded. Block acceptance averaged 66.5%, minimum 57.9%. This measures restart behavior. Local escape from a compressed mode remains unproven.

These figures use the same square Γ, spins, Hartree per particle and Ewald convention as the [QMBL snapshot and primary references](references.json). The 21/40 comparator comes from [patunz](https://github.com/quantum-many-body-leaderboard/open-problems/pull/7), the 26/50 SJ value from [Tanatar and Ceperley](https://doi.org/10.1103/PhysRevB.39.5005). The listed bars are context only. Neither improvement has been independently verified by QMBL.

## Which part of the wavefunction should move?

Restoring the original Jastrow at the output changes the amplitude by $U(y)-U(x)$ while retaining the same determinant and nodes. That [determinant-only convention](convention.json) lost 25.64 ± 2.17, 115.92 ± 6.70 and 179.14 ± 8.50 at 21/40, 21/15 and 26/15 respectively with the same spectral correction. Using the midpoint for the whole outer amplitude lost 1.24 ± 0.23, 7.33 ± 0.79 and 11.66 ± 1.04 there. Doubling Euler subdivisions at fixed duration instead saved just 0.04 ± 0.01 and 0.17 ± 0.08 at 21/40 and 26/15. [Mechanism and controls](mechanism.json).

The [pair tangent](cusp.json) gives a reason to restore only the shortest distances. At a coincidence, the median inverse relative stretch was 1.062 at 21/40 and about 1.115 on the 16-step 26/50 state. This distorts the input radial cusp. Define the smooth periodic distance away from coincidence $R_{ij}=L\|\sin(\pi(x_i-x_j))\|/\pi$, with sine taken componentwise. Add

$$
U_w(y)-U_w(x),\qquad U_w(x)=\sum_{i<j}\gamma_{ij}R_{ij} e^{-(R_{ij}/w)^2}
$$

with parallel and opposite slopes 1/3 and 1. This replaces the leading radial Jastrow term near contact. It does not prove exact cusps for the determinant or neural corrections. It leaves nodes unchanged.

At 21/40, $w=2\sqrt{r_s}$ saved 1.368 ± 0.142 over reciprocal. [Locking that width](radial.md) and using the already sampled second ensemble gave **1.336 ± 0.128**. This was a new contrast on reused draws. The same width on spectral at 15 lost 51, 346 and 200 for polarized 21, balanced 26 and imbalanced 26. The smaller $w=\sqrt{r_s}$ instead saved 2.41 ± 0.72, 9.27 ± 1.40 and 6.68 ± 0.72 there. These are [exploratory scans](radial_fix.json). Density and outer family changed together. Test a fixed fraction of spacing with matched outer shapes and a fresh seed before generalizing.
