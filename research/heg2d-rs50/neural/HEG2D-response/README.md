# Motion and amplitude in the square 2D electron gas

**Our best new 26-electron trial lowered the estimated energy by 5.21 ± 1.42 µHa per electron** relative to the [previous repaired eight-step spectral trial](../HEG2D-repair) at $r_s=50$. The most transferable quantity we found is the interaction between the displacement and amplitude changes. It stayed remarkably similar across four sizes of plain Slater–Jastrow–backflow (SJB) states. The coefficients that optimize those changes still depend on the starting correlations.

All results here are internal CPU estimates. A positive saving means lower energy. The [warning about earlier uncapped submissions](../HEG2D-hierarchy) remains in force. These trials have no verifier score. See [methods and replay](REPLAY.md) and [the response equation](RESPONSE.md).

## Why repeating the displacement can hurt

Let $E(d,b)$ be energy per electron in µHa. From a fractional coordinate $x$, take $8d$ successive steps $z\leftarrow z+D(z)/8$ to obtain $y=T_d(x)$. The trial satisfies $\Psi(y)=\Psi_0(x)\exp[bA(x)]$. The map moves the whole wavefunction. The same initial coordinates determine the extra amplitude. Use the [earlier spectral shape](../HEG2D-hierarchy/RESPONSE.md) for $A$ in this comparison.

| Change from 8 steps and amplitude multiplier 1 | Saving at 26/50 | Relative weight ESS |
|---|---:|---:|
| 16 steps only | −28.81 ± 1.12 | 90% |
| Amplitude multiplier 2 only | −27.44 ± 1.14 | 97% |
| Both changes together | +4.42 ± 1.37 | 93% |
| Both plus the new shape | **+5.21 ± 1.42** | 88% |

The [factorial analysis](split.json) is exploratory. The extra saving beyond the two individual effects is **60.67 ± 0.84**, with 59.59 ± 0.95 and 61.73 ± 1.45 in the separate runs. The gain from doubling both is much smaller because the individual changes are costly. This suggests testing matched amplitude corrections whenever repeating a displacement. Different coordinate conventions and starting states could produce different effects.

## A scaling hypothesis across electron counts

For a shorter interval define a mixed difference using the same shape in all four arms.

$$
I=E(1,\tfrac12)+E(\tfrac12,1)-E(1,1)-E(\tfrac12,\tfrac12).
$$

It measures how much more useful extra amplitude becomes when moving from four to eight steps. Dividing by the area of this rectangle gives the average of $-\partial_d\partial_b E$ when the family is smoothly interpolated. The finite difference itself needs no interpolation. Equivalently, knowing three corners and $I$ predicts the fourth. A large $I$ alone cannot tell us whether the combined change wins.

For plain square Γ cells the following empirical approximation fits a wide range of measurements.

$$
I(r_s)\ \approx\ 150(10/r_s)^{4/3}\quad\text{µHa per electron}.
$$

![Measured interaction relative to the empirical density rule](scaling.png)

| $r_s$ | Rounded prediction | 21 polarized | 26 balanced | 37 polarized | 42 balanced |
|---:|---:|---:|---:|---:|---:|
| 5 | 377.98 | 365.73 ± 16.58 | 358.44 ± 14.24 | — | — |
| 10 | 150.00 | 150.67 ± 3.57 | 147.84 ± 3.78 | 159.84 ± 11.03 | 146.00 ± 4.25 |
| 20 | 59.53 | 60.00 ± 1.16 | 59.78 ± 1.19 | 59.88 ± 1.27 | 58.83 ± 1.29 |
| 30 | 34.67 | 35.67 ± 0.58 | 34.48 ± 0.60 | 35.49 ± 0.68 | 35.37 ± 1.07 |

The [unrounded fit](scaling.json) uses only the 21 and 26 means at 10 and 20. It gives $149.26(10/r_s)^{1.3175}$ with exponent SE 0.032. It predicts **371.99 ± 13.95** at 5 and **35.10 ± 0.85** at 30. At 5, exponents 1 and 1.5 normalized at 10 predict 298.51 and 422.16. These are empirical comparisons. We saw the 10–30 results before choosing the power law. We [recorded the prediction at 5](scaling.md) before recovering the missing four-step series there. The same trajectories had already been used at eight steps. The [table](size.json) uses second halves of chains. A [first-half cross-check](scaling_check.json) at 5 gives 367.31 ± 15.55 and 375.89 ± 18.15. Each starting checkpoint was previously optimized for its own system.

**Where it fails.** Full-strength neural trials at 30, 40 and 50 gave 32.04 ± 0.54, 23.39 ± 0.83 and 17.81 ± 0.61 against rounded predictions of 34.67, 23.62 and 17.54. The first misses by about five measurement errors. At half strength those values fall to 31.68, 21.14 and 15.86. The [eight-to-sixteen-step interval](coupling.json) has different curvature. Multiplying the shorter-interval rule by four at 50 predicts 70.18 compared with 60.67 measured on the fresh bridge. No exact exponent, universal coefficient set or size-independent total energy follows.

## The new candidate and independent repeat

Let $P$ be the softened potential term, $H=\nabla D$ and $\kappa=L^2/(2\tau)$ as in [the derivation](RESPONSE.md). We [scanned](pathscan.json) 4, 8, 12 and 16 steps on earlier capped data. The 16-step estimate saved 7.23 ± 1.80 over eight-step spectral but retained only 16% relative weight ESS. We rounded the pilot coefficients into a [fixed candidate](candidate.py) before sampling a new distribution. Use $d=b=2$ with

$$
A(x)=\frac32P-\kappa D^T f(H)D,\qquad
f(h)=\frac{(2/3+11h/3)^2}{1+16h^2}.
$$

| Trial on the geometric bridge | Gain over 8-step spectral | Gain over 16-step spectral |
|---|---:|---:|
| [First 24 chains](bridge.json) | 4.27 ± 2.19 | 0.71 ± 0.22 |
| [New 24 chains](repeat.json) | 6.20 ± 1.86 | 0.89 ± 0.25 |
| [Pooled 48 chains](pooled.json) | **5.21 ± 1.42** | **0.80 ± 0.16** |

The first run's even and odd estimates differed substantially, 0.36 ± 2.62 and 8.11 ± 3.25. We decided to repeat and pool after seeing that split. The repeat gave 5.90 ± 2.89 and 6.43 ± 2.57. Omitting any one pooled chain yielded gains between 4.66 and 5.73. Relative weight ESS was 82% for short and 88% for long. The paired influence split R̂ was 1.013, with individual values up to 1.029. Residual mixing bias remains possible.

![Effect of the starting correlations and breakdown of the repeated comparison](comparison.png)

**Transfer check.** On reused neural samples at full strength the new shape versus the old shape at 16 steps gave −2.08 ± 1.15 at 30, −1.80 ± 0.74 at 40 and +1.16 ± 0.35 at 50. Using the [response rule](RESPONSE.md) to compute coefficients on each pilot instead gave +8.09 ± 4.91, +4.29 ± 1.17 and +1.18 ± 0.29. [All contrasts](transfer.json) are exploratory. The next useful test is a fresh plain cell at an intermediate density with both spin sectors, followed by a 16-step comparison using the same whole-wavefunction convention. Keep the two questions separate. Can we predict the mixed difference, and can we also predict the two individual costs well enough to choose a duration?
