# Separating the density response of the smoothing length

[Earlier three targets and contact tests](WAVES.md) · [Prospective lock at 8](https://github.com/jjoshua2/open-problems/commit/4ba663ef13db63e0ec0c777f142dc933b53a7152) · [Decisions](lock08.md) · [Full prediction](predicted08.json)

## What changed after seeing the earlier results

In the screened finite-shell oscillator, the collective coupling energy I can be right at a single radius while its derivative is wrong. Use the [factorization](MODES.md) for the four-corner difference, now with the ideal-shell $v=1/S$ and spectator screening. With $j=(1+h/8)^{-8}$, $k=j^2$, $x=v-1-A$, $y=v-1-2A$,

$$
I=\frac{10^6}{4Nr^2}\sum_{q\in K_+}q^2(k-j)A
\left[1+\frac{v^2(jkxy-1)}{(1+jx)(1+jy)(1+kx)(1+ky)}\right].
$$

For a dot denoting a log-radius derivative, write $A=P+Q[1/4+S R]$, $R=f(h)-1/4$, $a=2\sqrt\tau q/r$. Then

$$
\dot v=4rS/q^3,\quad
\dot A=A/2-\frac{10\tau}{3rq}\frac{ae^{-a^2}}{2\sqrt\pi}-Q R S^2\dot v .
$$

The last two terms are the erfc width and spectator responses. Differentiate the rational function before summation. The same derivation works for $S/S_0$ by scaling R by $1/S_0$. [Analytic derivatives](wave_exponent.py) agree with central differences of the original four-corner energies to within $10^{-7}$. These contributions to $\alpha=-\dot I/I$ are **retrospective**.

| Cell | Scale and variance | Width | Spectator | Sum | Measured |
|---|---:|---:|---:|---:|---:|
| 45 polarized at 22 | 1.407 | −.116 | .013 | 1.304 | 1.442 ± .049 |
| 50 balanced at 22 | 1.397 | −.115 | .014 | 1.295 | 1.393 ± .061 |
| 37 polarized at 10 | 1.360 | −.171 | .018 | 1.207 | 1.306 ± .065 |

This suggests that the effective width may vary too quickly. For example, fixing the dimensionless width at its value for 20 gives exponents 1.418, 1.409, 1.383, yet worsens the overall absolute energy error. We tested two contributions to the variance of a Gaussian smearing, one fixed in spacing units and one following the trial diffusion length. In the erfc argument alone take

$$
\boxed{c_{\rm eff}^2=\tfrac12[c(r)^2+c(20)^2]},\qquad c(r)=2\sqrt{\tau(r)}/r.
$$

Convolving two independent Gaussians of widths $c(r)/\sqrt2$ and $c(20)/\sqrt2$ adds the variances. This identity motivates the equation. The equal contributions and reference radius are empirical. The new log slope of the width is $-1/[4(1+\sqrt{r/20})]$. The actual trial, Coulomb Hamiltonian and other oscillator prefactors are unchanged.

[All controls and errors](wave_width.json) use the same mixed archive as the exchange comparison. Rows include repeats and differing trials. These are descriptive mean absolute errors in µHa/e.

| Width or comparison | 10–15 (8) | 20–25 (15) | 30–40 (14) | All 37 |
|---|---:|---:|---:|---:|
| Original variable | 6.31 | .76 | .45 | 1.84 |
| Fixed at 20 | 5.52 | .99 | 1.59 | 2.19 |
| Fixed at 30 | 12.18 | 2.16 | .56 | 3.72 |
| Geometric mean | 2.33 | .79 | .83 | 1.14 |
| Equal variances | 2.20 | .79 | .87 | 1.12 |
| Geometric below 20, original above | 2.33 | .76 | .45 | .98 |
| Empirical 4/3 | 2.88 | .94 | .77 | 1.30 |

The piecewise rule has the smallest overall error but introduces a kink in the density response. We chose the smooth equal-variance rule for its dense-region performance before the new draw. Selection on this archive precludes a blind claim. No asymptotic exponent is established.

## Prospective test at radius 8

[Data and decisions](wave_results/test08.json) · [Independent checks](wave_results/test08_validation.json) · [Protocol](lock08.md)

We changed only the target radius and shell using the same normalized 26/30 balanced source. The 29-electron system is fully polarized. Its legacy file key ends in 08 so that code replacing the final two characters still works. The instance, box, sampler and all derivatives use numeric radius 8. The separate [driver](wave_eight.py) preserves the earlier generator's range checks outside this instance.

**The measured spectral coupling was 201.82 ± 5.81 µHa/e.** The equal-variance prediction passed the predeclared point criterion, while its local density derivative missed. The empirical power also passed the value test. The new and empirical values are much closer together than one sampling error.

| Model | I | Local exponent |
|---|---:|---:|
| Original variable width | 187.58 | 1.183 |
| Equal variances, frozen | 201.26 | 1.271 |
| Geometric mean | 202.94 | 1.291 |
| Fixed at 20 | 216.93 | 1.373 |
| Empirical power | 201.98 | 1.333 |
| Observed | **201.82 ± 5.81** | **1.142 ± .096** |

The point tolerances were 3 for I and .10 for the equal-variance exponent. Its slope miss is only about 1.35 sampling SE. The original variable width missed the value by 2.45 SE. The two estimates of I and its derivative from this sample are correlated. No model selection significance is claimed.

An informative retrospective comparison uses [the same 29-electron trial at 12](changes12.json). The secant exponent is

$$
\frac{\log(201.819/117.383)}{\log(12/8)}=1.337\pm .085
$$

using independent ensemble errors. At 12 the local exponent was 1.292 ± .048. At 8 the frozen fractional state gives 1.162 ± .050, the square-root response 1.143 ± .095 and the full response 1.142 ± .096. The extra cusp carrier changes this last slope very little. The finite-difference check of the four cost derivatives had maximum error below .000002 µHa/e on 32 rows. This distinguishes a power describing an interval from the unresolved question of a universal local exponent.

### Other transferred predictions

The new neutral profile saved **10.43 ± 4.14** µHa/e vs one third, forecast +7.82. All 24 delete-one-chain estimates were positive, ranging from 7.81 to 11.19. Against the flat-source profile it saved 8.29 ± 2.23. Its fitted scalar comparison saved 5.93 ± 5.76 and is retrospective. The final energy was −101363.70 ± 54.73 µHa/e. The radial quarter term alone saved 3.41 ± 1.18 on the reciprocal control. No parallel determinant patch was used.

| Quantity | Forecast | Measured | Locked decision |
|---|---:|---:|---|
| Scalar optimum | .532 | .729 ± .117 | Miss |
| Normalization shift | 1.241 | 1.203 ± .014 | Pass |
| ΔM | −155.06 | −150.56 ± 4.22 | Pass |
| ΔA | 122.99 | 121.26 ± 3.28 | Pass |
| ΔI | 2.62 | −1.00 ± 1.69 | Miss |
| ΔG by addition | −29.45 | −30.29 ± 5.80 | Descriptive |

Absolute M, A and G were −91.09 ± 24.56, −103.22 ± 9.57 and 7.51 ± 30.48. The signed cancellation and the failed small ΔI remain important constraints.

The [earlier safeguards](WAVES.md#sampling-failures-and-replay) were kept with seed 1780400, 24 independent alternating starts, warmup 4800, stride 64 and 80 saved rows each. No restarts. The profile ESS fraction was .565 and peak chain mass .056. Minimum move acceptance was .402. All compression checks were negative. The largest direct split discrepancy was 2.920 SE on fixed vs base, near the cutoff of 3. For I, start and time discrepancies were 1.55 and .57 SE. A replication would be useful, especially for the slope.

## Replay

Use the environment in [WAVES.md](WAVES.md). Run bash replay_eight.sh from this directory. This also replays the earlier three cells. Add --full to repeat mesh and volume checks on those three. The [separate regeneration script](regenerate_eight.sh) overwrites radius 8 outputs in a disposable checkout. Add --sample only when deliberately repeating the fresh draw. The width experiment does not alter the earlier three-cell forecast, archive or decisions.
