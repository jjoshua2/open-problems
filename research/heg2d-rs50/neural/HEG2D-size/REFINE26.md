# Improving the 26-electron model

[Earlier charge response](SPIN.md) · [Angular state](angular26.py) · [Neural 16-step state](refine_long.py) · [Sampling proposal](refine_proposal.py) · [Fresh results](refine26/tilt.json)

The portable 26-electron source benefits from adding two local angular moments. The separately optimized capped neural model needs a different correction. An eight-shell approximation to the change of sampling distribution also makes it practical to measure small gains on the longer neural trial using local chains.

All numbers are µHa per electron, positive for savings. Errors are estimated sampling SE. Use the paired errors for differences. The five new ensembles are independent by seed. Each comparison within an ensemble shares draws. These are internal variational tests in the square periodic unpolarized 26-electron cell. No claim of an official score, exact ground-state error or universal spin rule follows.

## Main results in order of decision

| State and test | Prediction before sampling | Observed paired saving | Weight ESS fraction for new state |
|---|---:|---:|---:|
| Portable at 30, angular vs flat | 20 within 8 | 24.85 ± 2.72 | .330 |
| Portable at 50, same rule | 12 within 8 | 13.40 ± 1.99 | .158 |
| Capped spectral at 50, half angular | positive | **−.772 ± .277** | .552 |
| Capped spectral at 50, fitted radial on independent repeat | .4 within .25 | .609 ± .107 | .595 |
| Capped 16-step at 50, same fitted radial, new proposal | .4 within .3 | .492 ± .103 | .711 |

The [angular](https://github.com/jjoshua2/open-problems/commit/7ee79395dcc55ce739ff5c275c5fa0433a13a63c), [neural](https://github.com/jjoshua2/open-problems/commit/aa02262eae4d11cb6fabe3c3e53eda4527865dcd), [pair](https://github.com/jjoshua2/open-problems/commit/91d08da1343bcf3362e05421944d85e8573e847b) and [new proposal](https://github.com/jjoshua2/open-problems/commit/855b0026d79f574ea80426afa719b05a626fac97) commits precede the respective draws. A sign or tolerance is a point test. Only the first two rows concern transfer from the balanced source at 30. The last two use one shared fit from an earlier neural sample at 50. The pair trial on the longer map was chosen after retrospective checks, verified on fresh draws and never refit on that map.

### Which state to use

For the inexpensive transfer rule keep the new angular version. Its energies at 30 and 50 were −31939.13 ± 9.95 and −19773.54 ± 8.82. For this specific 26/50 system the strongest candidate tested here is the capped neural 16-step trial with the new radial term. The fresh tilted sample gave −19816.18 ± 2.99 vs −19815.69 ± 3.02 without it. The much tighter paired result was positive on every delete-chain subset (.448 to .525). The same sample estimates a saving of 5.84 ± 2.36 over the capped eight-step spectral state, including 5.35 ± 2.41 for length and shape alone. This uses only local moves and spin swaps. See [the previous bridge study](../HEG2D-mixed/README.md) for the different sampling method and its initial refresh problem.

## Angular equation

Start with the [flat Gaussian and radial quarter model](WAVES.md). At fractional input separation $x_{ij}$, box side L and radius r, let

$$
z_{ij}=(L/\pi r)^2\sum_\alpha\sin^2(\pi x_{ij,\alpha}),\qquad
v_{ij}=\frac{L}{2\pi r a}\left[\sin(2\pi x_{ij,1})+i\sin(2\pi x_{ij,2})\right].
$$

Write $W_{ij}=\exp(-z_{ij}/a^2)$, $S(u)=4u/(4+u)$ and define

$$
B_m(a)=\sum_i S\left(\left|\sum_{j\ne i} W_{ij}v_{ij}^m\right|^2\right).
$$

The compact addition to the input log amplitude is

$$
\Delta U=\frac{\sqrt{r/30}}4
\left[\sum_{a\in\{0.8,1.3\}}\left(B_1(a)-B_2(a)\right)-\tfrac12 B_2(2)\right].
$$

The dipole measures local imbalance and the quadrupole measures local shear. Squaring the complex sum yields a radial self term and cross terms proportional to $\cos(m(\theta_{ij}-\theta_{ik}))$ for the angles of the sine vectors. This explicitly includes three-electron geometry. Saturation introduces higher orders and bounds each center's contribution by 4 per moment. Translation, exchange and square symmetries are preserved. The smooth symmetric addition has zero relative linear cusp term and leaves nodes unchanged. It does not repair a pre-existing determinant cusp error. The signs, widths and saturation are empirical. The square-root factor continues the earlier log-Jastrow scaling. Two densities do not determine its exponent.

The search used two earlier 26/30 samples, with spin checks at 22. The [32 directions](refine_model.py) cover charge and spin pairs, local scalar, vector, traceless tensor and spin magnitudes and eight Fourier shells. In the [development scan](refine26/development.json), fitting all directions at regularization .1 left weight ESS fractions .10 and .12, both rejected. The compact rule gave 20.11 ± 2.54 and 20.84 ± 2.72 on these same draws. Other [archived results](refine26/archive.json) at 22 include 25.43 ± 3.41 for 13+13, 18.85 ± 3.03 for 21+5, 25.00 ± 3.49 for 25+1, 30.13 ± 6.92 for 25+25 and 11.01 ± 6.38 for 45+0. These are retrospective. The last case uses the neutral profile.

### Where the gain comes from

At [30](refine26/score30.json) the dipole alone saved 3.79 ± 1.59 and the quadrupole 12.84 ± 3.16. Their interaction saved another **8.22 ± .68**. Reversing the quadrupole sign lost 49.18 ± 3.96. At [50](refine26/score50.json) shear alone failed overlap (.114), as did linear density scaling (.148). Exclude all contrasts requiring those arms. The vector alone saved 4.99 ± 1.21, constant strength saved 11.58 ± 1.55 and reversed shear lost 19.27 ± 2.95. The primary ESS of .158 is marginal even though the two start groups gave 13.34 ± 2.39 and 13.45 ± 3.18.

For log coefficients b and fixed input features F, the normalized estimate uses the old weights times $\exp(2F b)$ and the pointwise energy

$$
e(b)=e_0+l^Tb+b^TKb,\quad
K=s\,G^TG,\quad l=2s(G^Tg-B^Tu),\quad s=10^6/(2NL^2).
$$

Here $u$ is the sampling base log gradient, $B=\nabla F$ in fractional input coordinates, $G=J^{-T}B$, $g$ is the current transported log gradient including the output radial term if present, and J is the motion Jacobian. This is the existing integration-by-parts estimator with exact amplitude reweighting. The derivative is $d=\langle l\rangle+2\operatorname{Cov}(e_0,F)$. Use $H=\langle K\rangle$ as a positive kinetic metric. A regularized step is

$$
b=-\tfrac12(H+\lambda\operatorname{diag}H)^{-1}d.
$$

The metric omits changes of the normalized distribution in the curvature. It predicts mixed savings $-2b_V^TH b_H$ of 7.86 at 30, close to 8.22, and 11.26 at 22 balanced vs 11.90 ± .66. These are same-draw diagnostics. For the capped spectral trial at half strength it gives 1.09 vs 1.064 ± .034. Favorable coupling can survive even when the full update costs energy. The first-order incentive at half strength there is only .524 against a quadratic cost of 1.230. In contrast the plain 50 model at full strength has 20.666 against 5.485. This comparison also changes the existing amplitude rule. It cannot attribute the difference solely to neural backflow. For related energy minimization and Hessian noise see [Umrigar and Filippi](https://doi.org/10.1103/PhysRevLett.94.150201). The metric here is a surrogate.

## A smaller correction for the stronger model

The [first capped sample](refine26/neural.json) rejected the angular hypothesis even though all its weight tests passed. Full strength lost 4.04 ± .54. The half-strength loss repeated at .571 ± .306 on a [second sample](refine26/second_paired.json). We retained the original spectral motion and displacement cap at 4. No uncapped checkpoint estimate is used.

On the first sample, [two-way chain splits](refine26/neural_search.json) with balanced starts favored a short-range spin-independent correction. At regularization .001 fitting the six pair features on each half saved .35 ± .16 and .31 ± .14 on the opposite halves. Fitting only charge shells lost .23 on both. Large spin changes sometimes failed overlap. The split comparison informed model selection and is exploratory. Applying the kinetic solve once to all first-sample chains gave

$$
\Delta U_{\rm pair}=\sum_{i<j}\sum_{a} c_a \exp(-z_{ij}/a^2).
$$

| Width | .45 | .7 | 1 | 1.45 | 2 | 3 |
|---|---:|---:|---:|---:|---:|---:|
| Coefficient | 2.06703 | −.82475 | .48462 | −.26589 | .18375 | −.03551 |

Use [unrounded coefficients](refine26/pairs.json). The slope at zero is unchanged. Training savings were .494 ± .096. On the fresh second sample the measured saving was .609 ± .107 with delete-chain range .576–.639, ESS .595 and maximum chain mass .052. Stronger regularization saved .363 ± .071, doubling the primary coefficients saved .459 ± .195, and a two-term rounding saved .144 ± .084. Adding a long spin term gave .967 ± .782. Its incremental benefit is unclear. Applying this neural pair fit on top of the portable angular model was also tried informally, with negative point savings at 30. Do not stack the two corrections by default.

## Direct sampling for the longer neural model

The 16-step trial uses [the earlier long coefficients](../HEG2D-response/candidate.py). On ordinary capped draws the first [long comparison](refine26/long_neural.json) failed weight overlap (.134 and .142). The [second](refine26/long_second.json) was marginal (.165 and .174) with a retrospective .399 ± .187 gain.

Let $a(x)$ be the long input log change plus half the log Jacobian, so the uncorrected long density relative to the capped sampling density is proportional to $e^{2a}$. Regress a on the eight centered charge shells of the first sample, obtaining $t(x)$ with [fixed coefficients](refine26/proposal.json). This uses no local-energy target. The held second sample gave $R^2=.848$. Draw from the capped density times $e^{2t}$, subtract $2t$ in every physical log weight and retain the original capped gradients and local energy in the integral. For expectations under the original density, the population weight ESS fraction under this change is

$$
\eta(t)=\frac{\langle e^{2a}\rangle^2}{\langle e^{2t}\rangle\langle e^{4a-2t}\rangle}.
$$

This follows by taking the first and second moments of $e^{2(a-t)}$ under the proposal. The expression is exact in the population. Its old-sample estimates can miss rare configurations. They forecast .721 and .725. The [fresh measured fraction](refine26/tilt.json) was .722 without and .711 with the extra pair term. The sampling-only tilt is **not part of the trial state**. Weight ESS excludes chain autocorrelation.

The new 16-step comparison passed, including a 2.10 SE time split for the small paired difference. The same draws gave .267 ± .155 at eight steps, weaker than the earlier .609 ± .107. The difference is about 1.8 combined SE. No selection or pooling of these estimates. All five ensembles used 24 alternating uniform and .14-compressed starts, 4800 warmup, 64 stride, 80 retained per chain, no refresh and no restarts. Require movement, weight ESS ≥.15, peak chain mass ≤.25, rank and folded split R-hat ≤1.05, start/time discrepancies ≤3 SE, and negative volume-adjusted compression tests. Errors use the larger of blocking and chain jackknife. Rejected estimates are recorded. Finite screens cannot rule out all rare modes or finite-sample bias.

## Reproduction

From this directory in a full branch checkout use the [existing Python and C++ environment](MODES.md#replay). The short run checks inherited and new manifests, reconstructs the registered coefficients, paired estimates and gates from saved projections and inspects the independent checks. The full run additionally recomputes the original proposal fit, neural angular comparison, 16-step contrasts, tilted arms and the fresh portable estimates from raw draws.

~~~bash
bash replay_refine.sh
bash replay_refine.sh --full
source env.sh
python - <<'PY'
import numpy as np
import angular26, refine_holdout, refine_long
inst, p = angular26.trial(50)
portable = angular26.build(inst)
neural = dict(np.load('../bf2_frozen.npz'))
eight = refine_holdout.build(inst)
sixteen = refine_long.build(inst)
# Use portable(p, x) or sixteen(neural, x) with batched Cartesian positions in bohr.
PY
~~~

In a disposable copy run bash regenerate_refine.sh to rebuild the search and validation artifacts. Add --sample to repeat the five draws. Regeneration overwrites files and may change hashes. Keep the frozen trials and proposal when repeating. The capped checks compare Cartesian energies, log magnitudes, gradients and signs, including exchange and translation on the eight-step trial. The 16-step check compares the independent forward and inverse implementations. The [proposal check](refine26/check_tilt.json) also tests the modified sampler's local energy and charge log ratio. The portable generators set cutoff to the half-side before drawing, including a one-ULP correction at 50.
