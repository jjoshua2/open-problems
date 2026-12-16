# How the 26-electron energy changes with flow length

[Starting state](REFINE26.md) · [Wavefunction](arc_state.py) · [Registered tests](arc/decisions.json) · [Price tests](arc/prices.json) · [Replay](replay_arc.sh)

All savings are old energy minus new energy in µHa per electron. Positive is better. The system is a periodic square at Γ, 13 up and 13 down. This study changes flow length and density at one size. The measured gains depend on the reference chosen.

**Practical decision.** Keep the capped 16-step state with its six radial terms as the low-cost reference. The new equation substantially reduces the cost of going farther at fixed length. In the balanced experiment it recovered 13.54 ± 1.08 at 32 steps, almost exactly offsetting the 14.06 ± 2.86 penalty of naively extending the old law. The paired net saving over old 16 was −0.52 ± 3.23. A longer map is useful for studying the error terms. The evidence for changing the default length is weak.

## A positive spectral continuation

Use the prior [field](../HEG2D-response/state.py) $D$ in fractional coordinates for $m$ steps $x\gets x+D(x)/8$. Evaluate the log correction on the input. Write $H=\partial D/\partial x$, $P=-\tau V_\ell$ for the softened periodic potential term and $\kappa=L^2/(2\tau)$. Use total coefficients over the entire map.

$$
A_m=pP-\kappa D^T(x_0 I+y_0 H)^2(I+16H^2)^{-1}D+
\sum_{i<j}\sum_{a} c_a e^{-z_{ij}/a^2}.
$$

Here $z_{ij}=(26/\pi)\sum_\alpha\sin^2(\pi x_{ij,\alpha})$ and $a$ runs over 0.45, 0.7, 1, 1.45, 2, 3. The smooth pair additions have zero derivative at coincidence. The four stored spectral entries are $(p,y_0^2/16,x_0^2-y_0^2/16,2x_0y_0)$. The old baseline multiplies the raw spectral vector for $(3/2,2/3,11/3)$ by $m/8$ while retaining the previous six fixed radial terms.

On the previous tilted sample at 50, [fit](arc_fit.py) each length independently by minimizing $d^T\delta+\delta^TK\delta+0.01\sum_{a} K_{aa}\delta_a^2$ over the square family. Here $d$ is the empirical energy derivative, $K$ is the positive kinetic metric, and only radial coordinates enter the penalty. The [unconstrained searches](arc/search.json) include negative spectral eigenvalues and failed overlap. The first fresh draw tests the [separate fits](arc/positive.json). Later experiments keep just two anchors from that development sample. For $u=(p,x_0,y_0,c_1,\ldots,c_6)$ use

$$
t=(m-16)/4,\qquad u_m=u_{16}+t(u_{20}-u_{16}).
$$

On an eigenmode $h$ of the symmetric strain, let $f=x_0+y_0h$. Then

$$
(f_{16}+t\Delta f)^2-[(1-t)f_{16}^2+t f_{20}^2]=t(t-1)(\Delta f)^2.
$$

This is the additional nonnegative cost beyond the raw secant for $t>1$. It keeps the numerator positive semidefinite at every length. [Implementation](arc_affine.py) calls the new rule fit, the raw secant chord, proportional scaling of all entries from 20 line, and proportional spectral plus radial secant slope. All four use identical motion at a given length. Previous denotes the independent fit at that length. No coefficients were optimized at 36 or 42.

## Separating length from amplitude

| Draw | Steps | Saving over old at same length | Saving over old 16 | New weight ESS fraction |
|---|---:|---:|---:|---:|
| Fresh 50, separate fit | 24 | 2.269 ± .633 | 3.706 ± 1.776 | .469 |
| Far 50, two anchors | 24 | 3.110 ± 1.077 | 4.537 ± 2.400 | .391 |
| Far 50 | 32 | 15.820 ± 1.937 | 7.521 ± 4.148 | .189 |
| Bridge 50 | 32 | 13.294 ± 1.453 | rejected | .425 |
| Balance 50 | 24 | 2.298 ± .453 | .007 ± 1.896 | .633 |
| Balance 50 | 32 | 13.539 ± 1.083 | −.520 ± 3.229 | .346 |
| Balance 50 | 36 | 24.503 ± 1.734 | −1.101 ± 4.054 | .201 |
| Dense 36 | 24 | 5.737 ± .916 | 3.395 ± 3.031 | .381 |
| Dense 36 | 28 | 13.63 ± 1.79 | 6.00 ± 4.79 | .213 |

Fresh 24 met the +3.68 forecast within 1.5, narrowly. Changing only the spectrum saved −.784, only the pair +1.744 and the interaction +1.309 ± .137. The simple rounded alternative saved just .437 ± .481. On far the extrapolation saved −.001 ± .123 and −.200 ± .535 over the independent 24 and 28 fits. At 32 it beat line by 9.07 ± 1.13. The far chord contrast at 32 failed diagnostics. The independent bridge and balance comparisons at 32 beat chord by 1.83 ± .58 and 1.83 ± .46, and line by 6.82 ± .99 and 6.88 ± .81. At 40 the bridge gain over old 40 was 39.88 ± 3.19, but the difference from extrapolated 24 was −5.16 ± 5.39. These are individual paired tests. No pooling or best-of-sample selection.

## Predicting four energy differences before sampling

The interaction between **two amplitude changes at the same length** switched sign around 26 steps on the two-anchor path at both 36 and 50. The previous independent fits did not do this at 28. The sign depends on the path through coefficient space. This interaction is distinct from the 4-to-8 motion and amplitude experiment below.

Write $J_m$ for the Jacobian of the whole map and $F$ for the 10 input features in raw coefficient order. In the [mixed estimator](../HEG2D-mixed/THEORY.md), the per-draw kinetic quadratic in a coefficient change has matrix

$$
K_i=\frac{10^6}{2NL^2}(\nabla F)^T J_m^{-1}J_m^{-T}(\nabla F).
$$

For spectral and radial changes $x,y$, the per-draw mixed saving is exactly $-2x^TK_i y$. Changing the weights also matters. With the four integrands $e_a$, signs $c=(-1,1,1,-1)$ in old, spectral, pair, combined order, normalized weights $w_a$ and their mean $\bar w$, the observed interaction splits exactly into

$$
I_{sp}=-2x^T\left(\sum_i\bar w_i K_i\right)y+
\sum_{a,i} c_a(w_{ai}-\bar w_i)e_{ai}.
$$

The first part can be measured directly with four saved arrays, since their constant and linear contributions cancel. At 42 the split at 24, 26 and 28 was respectively $1.56-.33$, $.10-.37$ and $-1.17-.47$. Thus the kinetic cross term changes sign, with reweighting advancing the switch. [Exact splits](arc/prices.json) include delete-chain SE. The other tests use the larger of two SE estimates.

### Two short matrices predict the longer trial

Average $K_i$ with the old trial weights on the prior 50 tilt data at 16 and 20. Call the two [10 by 10 matrices](arc/gram.json) $A,B$. In coordinates whitening $A$, hypothesize that each generalized eigenmode retains the same fractional change every four steps. This gives

$$
G_m=A^{1/2}(A^{-1/2}BA^{-1/2})^t A^{1/2}.
$$

The matrix geometry is standard, see [Bhatia and Holbrook](https://doi.org/10.1016/j.laa.2005.08.025). The hypothesis here is its use for extending this kinetic metric. All ten measured four-step multipliers lie between .753 and .960. For integer $t$, $G_{m+4}=G_m A^{-1}B$. This recurrence is basis covariant, preserves positivity and requires no additional configuration sampling.

Apply the density factors $\sqrt{50/r_s}$ on spectral coordinates and $50/r_s$ on radial coordinates to both change vectors before contraction. The spectral input features scale approximately as $\sqrt{r_s}$, the radial basis is fixed and the kinetic prefactor scales as $r_s^{-2}$. The radial coefficients themselves have already been scaled. This approximation neglects the changed soft width and the density dependence of the average. Use $\|v\|_G^2=v^TG_mv$. Approximate the final amplitude as stationary, so the loss of undoing a coefficient change is its squared norm. The four predictions are

$$
I_{sp}\simeq-2x^TG_my,\quad S=\|x+y\|_G^2,\quad
S_s=S-\|y\|_G^2,\quad S_p=S-\|x\|_G^2.
$$

The first equation needs no stationarity assumption. The last three use it and omit further curvature contributions from reweighting. These are matched savings over old at each length. They do not predict absolute energy.

### Locked interpolation test at 42

The model was developed after examining 36 and 50. At 42 we froze [every prediction](arc/metric_lock.json) before a new sample, including previously unmeasured 26 and 30. Values are in µHa/e. All 36 contrasts passed sampling gates. Nine lengths share one ensemble.

| Steps | Predicted interaction | Measured interaction | Predicted joint saving | Measured joint saving |
|---:|---:|---:|---:|---:|
| 16 | 8.24 | 7.91 ± .40 | .38 | .19 ± .23 |
| 18 | 6.33 | 6.23 ± .26 | .64 | .25 ± .32 |
| 20 | 4.49 | 4.52 ± .19 | 1.26 | .76 ± .42 |
| 22 | 2.78 | 2.84 ± .18 | 2.37 | 1.83 ± .52 |
| 24 | 1.22 | 1.23 ± .17 | 4.08 | 3.58 ± .64 |
| 26 | −.16 | −.27 ± .17 | 6.49 | 6.15 ± .78 |
| 28 | −1.36 | −1.64 ± .17 | 9.67 | 9.65 ± .96 |
| 30 | −2.37 | −2.84 ± .19 | 13.65 | 14.25 ± 1.20 |
| 32 | −3.19 | −3.86 ± .22 | 18.45 | 20.06 ± 1.53 |

| MAE over nine lengths | Frozen 16 | Straight matrix secant | Geometric | Locked tolerance |
|---|---:|---:|---:|---:|
| Interaction | 1.085 | .519 | .228 | 1 and beat both |
| Joint | 6.126 | 2.070 | .521 | 2 |
| Spectral alone | 4.882 | 3.153 | 1.646 | 2 |
| Pair alone | 3.281 | **1.195** | 1.471 | 2 |

All point tests passed. The 26 sign remains individually uncertain. Geometric continuation underestimated the spectral saving on every row and overestimated the pair saving on every row. The joint signed residual is $1.646-1.471-.207=-.032$ up to rounding. This cancellation makes the combined estimate look better than either component. At 32 the joint saving over old 32 still gives −1.83 ± 5.50 relative to old 16.

A [retrospective correction](arc_residual.py) transported the omitted gradient from 16 or 20 along the same geodesic and also tested frozen and secant gradients. All five corrections made pair MAE worse on every ensemble when restricting to rows with all four comparisons admitted. At 42 transporting from 20 improved spectral MAE to 1.47 but worsened pair to 1.62 and joint to .73. Keep the original prediction. The residuals point toward different changes of the two single-arm response functions under reweighting. No post hoc offset has been incorporated.

## Density, cusp and motion

At density ratio $t_r=r_s/50$ freeze the determinant and fractional backflow. Multiply the uncapped log correlations by $\sqrt{t_r}$ and add $(t_r-\sqrt{t_r})C_{\rm cusp}$ using the [compact polynomial carrier](../HEG2D-tangent/kernel35.py). Scale each displacement cost inside its saturation function by $\sqrt{t_r}$. [Code](arc_density.py) checks the starting pair slopes $1/3$ and 1. This does not establish the full physical cusp after nonlinear transport. Scale the six radial coefficients by $\sqrt{t_r}$, recompute the physical spectral features and hold the dimensionless flow fixed. The scaled radial coefficients at 36 saved .388 ± .186 over leaving them unchanged at 24. At 16 the earlier radial addition alone saved 1.574 ± .242 over no radial change.

For the original spectral experiment let $E_{ij}$ use $i$ steps of motion and amplitude fraction $j/8$. The individual savings $M=E_{44}-E_{84}$ and $A=E_{44}-E_{48}$ at 36 were −5.62 ± 1.75 and −21.73 ± 4.63. The [motion-amplitude interaction](arc/components.json) $I=E_{84}+E_{48}-E_{44}-E_{88}$ was **27.199 ± 1.021** vs the locked $150(10/36)^{4/3}=27.187$. Net saving was −.14 ± 5.08. The power rule for this interaction alone cannot determine whether the whole change helps.

The [local derivative](arc_tangent.py) differentiates both integrands and normalized weights. If $C(q)$ is a capped displacement contribution and $U$ includes the radial, Fourier and neural terms outside the cap, the input tangent is

$$
\frac{d\log|\Psi_0|}{d\log r_s}=
\frac12\left(U+\sum_i q_i C'(q_i)+C_{\rm cusp}\right).
$$

The table gives cumulative contributions to $-d\log I/d\log r_s$. The first column of numbers includes explicit scaling and width change. SE for the final exponent is delete-chain jackknife. The derivative passed central difference checks to 0.0000013 on the first 32 draws of each ensemble.

| Input | Frozen starting correlations | Add U | Add capped term | Add carrier |
|---|---:|---:|---:|---:|
| 36, new | 1.164 | 1.542 | 1.408 | 1.414 ± .158 |
| 50, previous training | 1.120 | 1.549 | 1.401 | 1.408 ± .032 |
| 50, previous repeat | 1.137 | 1.455 | 1.339 | 1.344 ± .042 |

This gives a mechanism for an effective exponent near 4/3 in this range. The starting correlations raise the exponent, the capped displacement partly reverses that rise and the direct cusp term changes it by only .005 to .007. An exact constant exponent does not follow. The two 50 estimates of I were 17.183 and 17.270 vs 17.544 predicted. Transporting the ratios $M/I,A/I$ linearly in log radius from those two 50 samples to 36 retrospectively gives (−7.97, −17.39) and (−9.13, −18.70). Both overshoot the size of the motion cost and undershoot the amplitude cost. In each slope file, values are the four contrasts, five incremental exponent contributions, their cumulative sums and the four transported values.

## Why the angular correction reversed

[Matched at spectral 8](arc/angular.json), half the prior angular update saved 12.67 ± .79 on the portable 50 state but −.77 ± .28 and −.57 ± .31 on two capped neural ensembles. At zero motion, remove a fraction $\epsilon$ of the capped term $C$ while holding everything else fixed. The local kinetic approximation for adding $\lambda$ times the angular direction $D_a$ then gives

$$
S_a\simeq \lambda(-d_a+2\epsilon K_{aC})-\lambda^2K_{aa}.
$$

The cross term $K_{aC}$ was about 20, versus .094 for the neural amplitude. At half strength the predicted zero is .069 and .060 on the two samples. Measured savings changed sign between .05 and .10 removal on both. Removing all of C made the angular addition worth 10.51 ± .54 and 10.01 ± .64 relative to the weakened bases. Removing only the neural amplitude left the angular addition unfavorable at −1.38 ± .33 and −1.23 ± .39. This compares the marginal value of the angular term within each base. It does not recommend removing C.

The prospective spectral-8 test at 36 gave −2.106 ± 1.042 at full C and +1.347 ± .849 with 20% of C removed. The paired shift of **3.453 ± .291** is more precise than either sign. The evidence points to overlap with displacement correlations, with a smaller role for the neural amplitude in this test.

## Sampling and failures

Each draw uses 24 local chains alternating uniform and .14-compressed starts, spin swaps, 4800 warmup, stride 64 and 80 retained per chain. There are no refreshes, restarts or chain deletions for point estimates. Require nonzero moves, the lowest charge-mode diagnostic, rank and folded split R-hat ≤1.05, start and time split z ≤3, relative weight ESS ≥.15 and peak chain mass ≤.25. Check both arms and paired differences. The SE for savings is the larger of blocking and delete-chain jackknife. ESS here measures importance weights only. Repeated starts, diagnostics and finite pressure checks do not prove equilibration or exclude unseen modes.

[Checks](arc_check.py) include a compression scan on eight backgrounds down to .04, positive Jacobians, guide log ratios and energies, and JAX inverse-map log values, signs, exchange, translation and gradients for a selected length per run. The pressure requirement is negative change in log density including volume on every tested compression. [Other pressure checks](arc/pressure.json) cover the ablations and early spectral corners. Intermediate removals follow by linearity in the log. Pressure is a stress diagnostic here, not thermodynamic pressure.

[Guide](arc_guide.py) uses the [harmonic mode model](SHELL.md) for a log charge coefficient $d[A(q)-A(q_e)-h(q)]/26$, $q_e^2=4\pi(14.5)/26$. Here $A(q)$ is the potential plus strain approximation, $h(q)$ is the strain eigenvalue, and the last subtraction approximates half the leading Jacobian trace contribution. Centering the amplitude at the boundary between reciprocal shells 13 and 16 is a truncation hypothesis chosen on reused samples. The first three tests use $d=2.5,3.5,2.25$. These are sampling changes only. Subtract twice the entire guide shift from each log weight and retain the physical trial gradients. For background on distinct sampling distributions see [Trail and Maezono](https://doi.org/10.1063/1.3488651).

For an existing guide shift $x$, a target log shift $a$ including half the log Jacobian, and candidate guide $b$, the empirical log second moment is

$$
D_2=\log\sum e^{2(b-x)}+\log\sum e^{2(2a-b-x)}-2\log\sum e^{2(a-x)}.
$$

This is convex for linear guide parameters by the covariance Hessian of each log sum. The predicted weight fraction is $\exp(-D_2)$. On far, [fitting eight charges](arc_overlap.py) for the 28-step target gave .362 in sample. Adding a coefficient outside the capped displacement increased it to .576. Bridge sampled with that fitted multiplier .15136 and obtained .542. But old 16 in the same run fell to .143 and all comparisons to it were rejected.

[Balance](arc_balance.py) minimizes the maximum of the two objectives for old 16 and new 32 using far alone. Both constraints bind, with a convex combination of gradients vanishing at weight .276 on old 16. The sampling multiplier became .30150. Predictions at old 16, new 24 and new 32 were .390, .650 and .390. The fresh values .433, .633 and .346 passed all three tolerances. At 42 this guide transfers with square-root-scaled charge shifts and unchanged outer multiplier.

| Order | Pre-draw registration | Seed | Outcome and limits |
|---|---|---:|---|
| 1 | [Fresh](arc/lock.md) [2052544](https://github.com/jjoshua2/open-problems/commit/20525449fc08f416ea34a8ad29018a26fdd0e0cf) | 1781500 | Sign, price and overlap point tests passed. Rounded rule weak. |
| 2 | [Far](arc/far.md) [a57e0a8](https://github.com/jjoshua2/open-problems/commit/a57e0a8461c52963a28f47be116baccc200cdbff) | 1781600 | ESS .278 and .189 missed .30 and .20 forecasts. Reject 36 and 40 at .128 and .085. |
| 3 | [Dense](arc/dense.md) [d6311db](https://github.com/jjoshua2/open-problems/commit/d6311dbf2e020c353536798bca107db5714bf689) | 1781700 | Passed point tests including motion-amplitude interaction. |
| 4 | [Bridge](arc/bridge.md) [7c2d595](https://github.com/jjoshua2/open-problems/commit/7c2d595e27b0f2c1b867485f0d27faaa34b0c19e) | 1781800 | Improved overlap for long maps. Rejected old 16. |
| 5 | [Balance](arc/balance.md) [51149b9](https://github.com/jjoshua2/open-problems/commit/51149b95bce4ae25b067a0e48bf8769bb635ce82) | 1781900 | Missed net sign at 32. Net at 24 passes by .007, consistent with zero. Reject new 40 at .106. |
| 6 | [Metric](arc/metric.md) [b783306](https://github.com/jjoshua2/open-problems/commit/b783306935caaf60ed932ecf7e9ab525bcffa085) | 1782000 | Four error targets and sign switch passed. Single-arm errors partly cancel. |

The locks are sequential. Earlier results informed later designs. A point test is not a significance test. Comparisons in each row share samples and there is no multiple-testing correction. The original rejected trials remain rejected.

## Reproduction

From this directory use the existing CPU environment described in [the earlier study](REFINE26.md). Run **bash replay_arc.sh** for the checksum chain, fitted guide and physical parameter checks, estimators, all six sets of diagnostics and registered decisions from saved arrays. This checks the stored stress and derivative bounds. To rebuild the banks, derivative probes and JAX checks use **bash regenerate_arc.sh** in a disposable checkout with room for temporary arrays. Add **--sample** to redraw all six seeds. Regeneration writes results in place, leaving the locked predictions fixed. Compare numerical results, as binary hashes can depend on the environment. The quick replay does not rerun sampling.

After sourcing env.sh and compiling, an example using [arc_state.py](arc_state.py) is

~~~python
import numpy as np
import arc_state
instance, L, _ = arc_state.spec("metric")
psi = arc_state.build(instance, steps=26, tag="fit", name="metric")
params = dict(np.load("arc/metric_model.npz"))
# psi(params, positions) takes a batch of 52 Cartesian coordinates in bohr.
~~~

For 50 use name balance and ../bf2_frozen.npz. For 36 use dense and arc/dense_model.npz. Only use available lengths and physically admissible vectors. The calculations are internal variational tests with a learned starting state. No official leaderboard score or arbitrary-size solution is claimed.
