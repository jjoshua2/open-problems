# A neutral Gaussian correction that transfers across electron counts

[Earlier mode theory](MODES.md) · [Forecast fixed before sampling](https://github.com/jjoshua2/open-problems/commit/0f58cb9d174ebc20cbe881c85f4d5c8f151abbbb) · [Decision rules](wave_lock.md) · [Numerical predictions](wave_predictions.json) · [Matrix-free implementation and uncertainty](VOLUME.md)

**Two polarized tests improved by more than five estimated sampling errors.** A smaller gain in the balanced test is inconclusive. The simple scalar projection missed both polarized optima or hit a search boundary. The evidence favors keeping the wavelength dependence when transferring this particular source.

All three square Gamma-point cells used the same balanced 26-electron source at $r_s=30$, single radial compensation and no target fit. The source, six velocities, spin-transfer prescription and shape choice contain earlier empirical information. The new experiment tests the locked rule across two new sizes at 22 and a higher-density stress case at 10. Only the three new ensembles below are prospective. All energy estimates use dense transport and the original determinant. Units are µHa per electron. Positive savings lower energy. Errors are estimated one SE.

| Cell and data | Forecast saving vs H/3 | Observed saving | Delete-one-chain range | ESS fraction | Final variational energy |
|---|---:|---:|---:|---:|---:|
| [45 polarized, 22](wave_results/test45p.json) | 7.83 | **12.85 ± 2.09** | 11.82 to 13.56 | .242 | −42479.15 ± 16.17 |
| [50 balanced, 22](wave_results/test50b.json) | 1.32 | 1.44 ± .95 | 1.19 to 1.95 | .310 | −42390.85 ± 12.43 |
| [37 polarized, 10](wave_results/test10p.json) | 7.67 | **14.98 ± 2.77** | 13.78 to 15.79 | .466 | −84833.71 ± 35.85 |

The frozen primary gain criterion was a positive point estimate on each admitted contrast. The projected magnitudes underpriced both polarized gains. These are incremental savings against the previous widened core with H/3. Savings against the initial transferred state were 83.32 ± 15.57, 51.52 ± 9.61 and 46.56 ± 29.38. No ground-state error or leaderboard result follows from these differences.

## The equation

Use the [reciprocal and radial quarter state](FILTER.md), keeping its nodes. On the input side of the map, retain the widened core W and add

$$
F=\frac1N\sum_{k\in K_+} H_q f(x)(|\rho_k|^2-N),\qquad
H_q=-\frac{2p\tau}{rq}\operatorname{erfc}(cq)e^{-x},
$$

$$
q=r|k|,\quad r=r_s,\quad x=q^2/4,\quad
p=1+r/20,\quad \tau=\tau_{50}(r/50)^{3/2},\quad c=2\sqrt{\tau}/r.
$$

Use one mode per reciprocal pair. For conversion from the balanced source to full polarization take $f=x$. For a matched spin sector take $f=x(1-x/3)$. The old comparison is $f=1/3$. See [wave_state.py](wave_state.py) for the complete JAX state on these three targets. Both new profiles give $H_q f=O(q)$ at long wavelength, leaving the leading charge response alone.

The first profile is the negative derivative of a normalized Gaussian with respect to log squared width, evaluated at width one. In spacing coordinates put $y=|r_{ij}/r_s|^2$. The inverse transforms of $e^{-x}$, $xe^{-x}$ and $x^2e^{-x}$ are $G=e^{-y}/\pi$, $(1-y)G$ and $(2-4y+y^2)G$. The last two integrate to zero. In the family $x-bx^2$ the derivative of the real-space **source** with respect to y at contact is proportional to $-2+6b$. Requiring zero curvature uniquely gives $b=1/3$. This constraint applies before convolution with the softened Coulomb kernel. The spin choice and unit strength are hypotheses selected on earlier data. Neither follows from the cusp condition.

| Savings relative to | 45 polarized | 50 balanced | 37 polarized |
|---|---:|---:|---:|
| Opposite profile | 5.08 ± 1.29 | 3.15 ± 1.07 | 9.20 ± 1.62 |
| Projected scalar | 5.62 ± 1.75 | 1.67 ± .88 | 8.36 ± 2.56 |
| Retrospective scalar minimum on [−1,1] | boundary | 1.43 ± 1.00 | 3.38 ± 4.29 |

The opposite-profile control is useful because both shapes have identical leading small-q behavior. A fitted scalar remains competitive within uncertainty. A matched polarized source at the new sizes would distinguish spin conversion from polarization itself.

## A density equation with a known failure

[gradient_rule.py](gradient_rule.py) weights the profile by $w_q=10^6(q/r)^2 S(q)H_q^2/N$ over the resolved half-plane with ideal-shell RPA $S=(S_0^{-2}+8r/q^3)^{-1/2}$. If the profile were optimal in this diagonal quadratic metric, projection onto a scalar would give $\lambda=\sum w_q f/\sum w_q$ and the saving vs one third would be $\sum w_q(f-1/3)^2$. The first formula is an exact projection in that model. Identifying it with the reweighted energy minimum is a further approximation.

| Scalar test | 45 | 50 | 37 |
|---|---:|---:|---:|
| Forecast | .613 | .410 | .551 |
| Observed within [−1,1] | 1, reject | .307 ± .074, pass | .970 ± .096, miss |
| Forecast normalization shift | .649 | .041 | 1.01676 |
| Observed shift | reject | .039 ± .010, pass | .91611 ± .036, miss |

Point tolerances were .15 and .10. The last shift missed by .00065 beyond tolerance. [Exploratory widening](wide_results.json) to ±1.6 gives 1.007 ± .166 and shift .500 ± .016 for 45. This does not undo the rejection.

A size-independent limit is available for the pricing model. Replace S by the leading plasmon form $q^{3/2}/\sqrt{8r}$ and the mode sum by the half-plane integral. The total curvature becomes $10^6(p\tau/r^2)^2 J_0/\sqrt{8r}$. The moments of x are $J_m/J_0$ with

$$
J_m=\int_0^\infty q^{5/2} x^m e^{-2x}\operatorname{erfc}(cq)^2\,dq
=\frac{2\Gamma(s)}{\pi 4^m}\int_0^{\pi/4}B^{-s}\,d\theta,\quad
s=7/4+m,\quad B=1/2+c^2\csc^2\theta.
$$

Integrate the two Gaussian tails in polar coordinates, folding at $\pi/4$. The squared erfc becomes $4/\pi$ times the angular integral of $\exp(-c^2q^2\csc^2\theta)$. The radial integral then gives the gamma factor. Since $c\propto r^{-1/4}$, differentiate under the angular integral by multiplying by $s(B-1/2)/(2B)$ for the log-radius derivative. As $c\to0$ the projected coefficients tend to $7/8$ and $91/192$. The continuum coefficients at 22 are .620 and .411, close to the finite projections. Finite mode spacing alone cannot explain the polarized discrepancy. [Independent quadrature and derivative checks](gaussian_moments.json) cover 13 radii. This derivation concerns the profile metric only.

## Motion, amplitude and the apparent 4/3 law

Use the original spectral four corners of [MODES.md](MODES.md), with 0 denoting half and 1 full. $M=E_{00}-E_{10}$, $A=E_{00}-E_{01}$, $G=E_{00}-E_{11}$, $I=G-M-A$. The following tests are distinct from the profile gains. The locked full-strain oscillator predicted the **changes** on switching from doubled to single compensation.

| Forecast → observed | 45 | 50 | 37 |
|---|---:|---:|---:|
| ΔM | −24.89 → −26.98 ± .77 | .83 → .96 ± .46 | −89.61 → −91.06 ± 3.01 |
| ΔA | 20.14 → 23.94 ± 1.20 | −.41 → .17 ± .34 | 70.89 → 77.48 ± 2.13 |
| ΔI | 1.06 → 1.68 ± .40 | −.05 → .15 ± .13 | 2.33 → 2.69 ± 1.06 |
| ΔG by addition | −3.68 → −1.36 ± 1.67 | .38 → 1.28 ± .51 | −16.39 → −10.89 ± 3.51 |

All nine component changes passed the frozen tolerances of max(2, 20% of forecast) for M and A and 3 for I. The tolerances allow discrepancies of several SE. Near cancellation leaves ΔG poorly determined.

For absolute I, [screening.py](screening.py) weights the higher strain terms of the earlier oscillator by one correlated spectator mode, $f(0)+S(q)[f(h)-f(0)]$. This is a closure selected from development comparisons.

| Absolute quantities | 45 | 50 | 37 |
|---|---:|---:|---:|
| Screened I | 53.47 | 53.09 | 143.68 |
| Empirical $150(10/r)^{4/3}$ | 52.42 | 52.42 | 150.00 |
| Measured I | 54.38 ± 1.04 | 52.12 ± .94 | 154.14 ± 3.49 |
| Local $-d\log I/d\log r$ along normalized input | 1.442 ± .049 | 1.393 ± .061 | 1.306 ± .065 |
| Screened M → measured | −41.99 → −43.44 ± 2.89 | −39.32 → −5.94 ± 2.21 | −130.08 → −104.20 ± 12.67 |
| Screened A → measured | −88.37 → 9.09 ± 4.58 | −90.74 → −35.01 ± 2.78 | −102.43 → −50.23 ± 6.13 |

Both I predictors pass at 22 and fail the ±3 criterion at 10. The empirical miss there is about 1.2 SE. The absolute amplitude forecast even gets the sign wrong at 45. The same density and similar I at 45 and 50 hide a large spin dependence in M and A. This is a sharper constraint on a physical theory than fitting the exponent. The results leave 4/3 as an effective approximation.

Afterward we tried $S/S_0$ in place of S to remove ideal exchange from the spectator correction. The 37 prediction rises to 150.16, still outside tolerance. In the [heterogeneous retrospective comparison](exchange_results.json) the mean absolute errors for S, ratio and power are 6.31, 2.91, 2.88 on eight rows at 10–15 and .61, 1.17, .86 on 29 rows at 20–40. Repeated systems receive repeated weight. The [extra charge-mode test](edge/) extending the eight shells toward twice the Fermi wavevector did poorly at full strength and includes failed overlap. A next physical test is a spin-resolved conditional pair response constrained by [Gori-Giorgi, Moroni and Bachelet](https://arxiv.org/abs/cond-mat/0403050). No parameters from their fit were used here.

## Cusp errors can cancel

[Directional test](wave_contact.py) · [All directions, including coarse secants](wave_contact.json)

At contact, let G be the two-dimensional derivative mapping a relative displacement through eight steps. Each step multiplies it on the left by $I+(H_{00}-H_{0i})/8$ with the coincident pair indexed by 0 and i. An output unit direction e pulls back to $G^{-1}e$. For radial cusp slope γ, moving the short radial term from input to output must remove exactly

$$
gamma(|G^{-1}e|-1).
$$

The model-independent part here is the chain rule for this smooth, exchange-equivariant map. The radial term uses a chord distance and Gaussian window with scale $r/4$. They leave its first-order coefficient unchanged. For parallel spins, the backflow contribution from the [cofactor calculation](MODES.md) survives the radial change. The compact patch subtracts the linear part of parallel η times a cubic cutoff of support $.08r$.

We tested six saved backgrounds and four directions per channel, with both orientations and separations .0005 to .004 bohr. Extrapolate adjacent secant slopes to zero, removing log separation for same spin. Compare with 1/3 for parallel and 1 for opposite. The maximum discrepancy between the predicted and observed **change** was below $7.2\times10^{-8}$ across all 96 directions. The table gives median absolute slope errors in inverse bohr.

| Channel | Neither correction | Radial alone | Radial and parallel patch |
|---|---:|---:|---:|
| 45 parallel | .01650 | .03608 | .00000033 |
| 50 parallel | .00595 | .01778 | .00000053 |
| 37 parallel | .05956 | .08264 | .00000157 |
| 50 opposite | .05218 | .000000036 | .000000036 |

The radial correction exposes an opposing error in the parallel determinant. The worst residual after both changes was below .0000043. This local test does not cover exact nodes or simultaneous multiple coalescences. The parallel patch can alter the nodes, so it is excluded from every energy claim. In a separate fixed-node comparison on the reciprocal state alone, adding the radial quarter term saved .87 ± .20, 3.51 ± .70 and .81 ± .90 in table order by cell. Its energetic effect and its effect on the combined directional slope need not have the same sign.

## Sampling, failures and replay

Each cell used 24 independent chains with alternating uniform and .14-compressed starts, warmup 4800, stride 64 and 80 retained configurations per chain. No restarts. Require movement, weight ESS fraction at least .15, maximum chain mass .25, split rank and folded R-hat at most 1.05, start and time discrepancies at most 3 combined SE and negative volume-adjusted compression probes. Keep failures and exclude the affected comparisons. Paired errors use the larger of blocking and delete-chain jackknife. Fitted minima use delete-chain jackknife. Finite checks cannot ensure global stability. The validation files include Cartesian JAX checks, exchange, translation and compression. All three new primary contrasts passed.

Development reused 19 earlier ensembles including repeats. The selected shape gave positive point estimates on 18 admitted comparisons against H/3. The 37x comparison failed a split. Other exclusions include test37 against the optimum and projected scalar, and 58 against the neutral profile. [Shape alternatives](wave_trials.py) and [three-coefficient searches](wide_results.json) are exploratory, with optimizer failures on test12, 18, 18new, 26new, 42 and 58. The internal scan_flat label is a historical .2 coefficient control. The actual flat-source profile is labeled flat in the paired results. No significance or independent hit rate is inferred from the search.

Use the [existing environment](MODES.md#replay) in this directory of a full checkout. The short replay verifies hashes, rebuilds forecasts and energy comparisons, audits failures and pressure summaries, recomputes continuum moments and checks the cusp and conditional noise summaries. Add --full to repeat the particle mesh, matrix-free flow, determinant stress tests and common-probe numerical experiment.

~~~bash
bash replay_wave.sh
bash replay_wave.sh --full
source env.sh
python - <<'PY'
import wave_state
instance, params = wave_state.generate('test45p')
apply = wave_state.build(instance)
PY
~~~

In a disposable checkout, bash regenerate_wave.sh rebuilds the fresh banks, JAX and contact checks, comparisons and all dense conditional moments from saved configurations. Add --sample to repeat the three fresh draws. Regeneration overwrites data and can change binary hashes. The ordinary replay leaves the locked inputs intact.
