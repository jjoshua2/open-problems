# Density transfer and the two cusp corrections

**At 26 electrons and $r_s=30$, changing the shape of the input cusp correction recovered $371.8\pm25.5$ µHa per electron.** The resulting baseline was $1.1\pm12.3$ above a separately fitted trial. The same transfer equation worked within sampling uncertainty at 21, 37 and 42 electrons. This comparison is against existing plain Slater–Jastrow–backflow (SJB) trials. It establishes neither exact ground-state accuracy nor independence from the starting data.

[Equations, proof and literature](THEORY.md) · [Reproduction and safeguards](replay.md) · [Earlier mixed study](../HEG2D-mixed)

## The equation to take forward

Keep the fractional determinant including backflow fixed and transfer the input log-Jastrow at fixed spin and N by

$$U_{t}=\sqrt t\,U+(t-\sqrt t)C,\qquad t=r_s'/r_s.$$

C is a sum of spin-dependent pair primitives with exactly the original contact slope. Construct C by minimizing the area-weighted integral of the nonnegative slope in the available polynomial basis. This gives a shifted Jacobi polynomial squared with a smooth cutoff, no fitted width. [kernel35.py](kernel35.py) generates ordinary checkpoint coefficients. The map composes exactly across density steps. An earlier choice with the same contact derivative put too much of the correction at ordinary pair distances.

Each N uses its own synthetic 15 anchor, averaging its 10 and 20 fitted coefficients in fractional units. No 30 fit enters the transferred trials. The older fitted energies were known. These are square periodic closed shells at Gamma, polarized for 21 and 37, balanced for 26 and 42.

## Direct test at 30

All entries are µHa/e ± one estimated SE. Lower is better for the first two columns. The last two are savings, positive is better. The first column compares the starting states. The second uses the same reciprocal update on both. The third adds the outer radial fix to reciprocal on the transferred trial and compares that to the unmodified fitted starting state. The fourth isolates the incremental radial saving on the transferred trial.

| N | Transferred − fitted base | Transferred − fitted with reciprocal on both | Full saving vs plain fitted | Radial saving vs transferred reciprocal |
|---|---:|---:|---:|---:|
| 21 | +10.8 ± 8.0 | +6.9 ± 14.4 | 10.2 ± 13.9 | 0.74 ± 0.14 |
| 26 | +1.1 ± 12.3 | −12.2 ± 13.3 | 49.4 ± 12.0 | 2.28 ± 0.28 |
| 37 | −2.9 ± 8.7 | −6.5 ± 12.2 | 28.1 ± 10.5 | 0.74 ± 0.12 |
| 42 first, flagged | +3.8 ± 11.0 | +15.8 ± 14.1 | 30.3 ± 13.2 | 2.33 ± 0.38 |
| 42 independent | −4.2 ± 11.0 | +0.2 ± 16.6 | 45.6 ± 15.8 | 2.04 ± 0.32 |

[Retrospective estimates from 23 and 35](matched.json) motivated [the confirmation lock](https://github.com/jjoshua2/open-problems/commit/343c7fccd62395749184addc1e21587088ad14af). [Fresh chains](repeat.json) confirmed the predicted recovery over the first transfer at 26 and showed $57.0\pm13.5$ recovery at 21. These contrasts reuse the original comparison group. The absolute 26/30 energies were −31842.5 ± 10.1 transferred, −31843.6 ± 7.0 fitted, −31893.0 ± 9.7 transferred with reciprocal and radial fix. There is no resolved advantage over fitting when both use the same outer family.

The first 42/30 uniform and compressed starts differed by 3.08 combined SE on joint savings and 3.22 on reciprocal energy. [One fixed follow-up](https://github.com/jjoshua2/open-problems/commit/8f7ef040ec36a916cccbd1ffe3a0119c43cf425a) kept the same schedule. [Its respective discrepancies](follow.json) fell to 0.15 and 1.12, in the same direction. It passed all checks. Keep both samples separate. Slow mixing remains possible.

## Predicting the individual costs

Starting at half motion and half outer spectral amplitude, double motion alone (M), amplitude alone (A) or both (G). Savings are positive. The mixed contribution is $I=G-M-A$. Each entry below is a locked forecast → direct estimate ± observation SE. Forecasts use saved rows at smaller radii, known coefficients and the target Hamiltonian. They require evaluations on those rows, with no target optimization. Prediction errors and diagnostic splits are in [audit.json](audit.json).

| N / rs and input | M | A | I | G |
|---|---:|---:|---:|---:|
| 21/25 first | −45.9 → −47.7 ± 2.2 | 21.1 → 11.9 ± 2.6 | 45.7 → 44.7 ± 0.8 | 20.9 → 8.9 ± 3.9 |
| 26/25 first | −89.0 → −88.3 ± 3.4 | 74.5 → 69.8 ± 7.1 | 47.0 → 46.6 ± 1.5 | 32.6 → 28.2 ± 10.1 |
| 21/30 first | −47.0 → −50.3 ± 2.1 | 33.4 → 29.0 ± 3.5 | 35.8 → 37.2 ± 0.8 | 22.3 → 15.9 ± 4.4 |
| 26/30 first | −100.6 → −97.5 ± 3.9 | 111.1 → 103.7 ± 8.8 | 38.1 → 36.7 ± 1.6 | 48.7 → 43.0 ± 12.5 |
| 21/23 minimal | −18.3 → −20.2 ± 2.4 | −14.3 → −19.2 ± 2.0 | 49.6 → 50.4 ± 0.8 | 17.0 → 11.0 ± 3.3 |
| 26/23 minimal | −7.3 → −8.3 ± 3.7 | −22.8 → −23.4 ± 3.5 | 50.2 → 50.0 ± 1.0 | 20.1 → 18.3 ± 6.2 |
| 21/35 minimal | −15.0 → −15.2 ± 1.3 | −8.0 → −6.9 ± 1.7 | 28.5 → 28.2 ± 0.4 | 5.5 → 6.1 ± 2.3 |
| 26/35 minimal | −6.2 → −6.8 ± 1.2 | −3.9 → −5.6 ± 2.5 | 27.0 → 28.8 ± 0.5 | 16.9 → 16.4 ± 3.2 |

[First forecasts](https://github.com/jjoshua2/open-problems/commit/a1433d9683426a4281759c373d94f915e832c8fe) and [23 forecasts](https://github.com/jjoshua2/open-problems/commit/75b349fb835c9d245df629c6b3bc6b1f1a8d59e8) used 15 samples. Both [15→35 attempts](forecasts35.json) failed overlap. [23→35 bridge](https://github.com/jjoshua2/open-problems/commit/52d1370cccacbc3de3bc6dad7663e5114e16fa6d) retained the four corners with minimum relative ESS 0.153. Both 26/35 reciprocal forecasts failed at 0.108 and are excluded, even though the observed radial change was close. All eight direct trials passed the primary screens.

Mean absolute errors were 1.58, 4.27, 0.94, 4.69 for M,A,I,G. The largest deviation across the table was 1.59 combined SE. G is dependent, forecasts reuse rows and all four first-input A predictions were high. The density-only 4/3 and crossover estimates had I errors of 1.20 and 1.01 respectively. Eight correlated tests do not distinguish them.

The separate [30 test](confirmation.md) used the matched 21 and 26 M,A,I,G forecasts unchanged at 37 and 42. It missed I at 26 by 2.16 combined SE. At 37 it predicted M = −16.50 versus −20.88 ± 1.44, a 1.94 combined SE miss. On the 42 follow-up M was −10.79 ± 1.81 versus −7.03 predicted. All four initial direct estimates of M were more negative than predicted. Shell dependence remains a plausible missing term.

## Mechanism and remaining risks

1. Including the response of starting correlations moved the local I exponent at 15 from 1.169 and 1.157 to 1.300 ± .053 and 1.313 ± .065. Determinant changes contributed little locally. The result supports an effective 4/3 regime with density and state dependence.
2. The motion and amplitude directions nearly cancel in wavefunction space. At 26/30 changing the carrier took M from −97.5 to −7.9 and A from +103.7 to −11.0, while I moved from 36.7 to 33.6. A density-only predictor of the individual costs cannot distinguish these trials.
3. Most of the observed low-density outer radial gain survives a zero-contact-slope control. The full physical same-spin cusp actually deteriorated at 15 with the radial fix alone. A [local determinant patch](true_cusp.py) corrected the defect on forced contacts. Its energy remains untested. It can change nodes and needs fresh sampling. At high density the quarter-spacing outer correction itself failed badly.
4. Next test the patch with contact-biased sampling and independent physical-state chains at small N. A size-independent anchor and a scalable determinant/map calculation remain open. No official verifier run, leaderboard claim, PR or issue change.
