# A training penalty for the energy of close pairs

[Reservation](https://github.com/jjoshua2/open-problems/blob/6a55772e3999140f6bb00773c007b580dcdc405a/claims/X-heg-window21.md) · [holdout plan](https://github.com/jjoshua2/open-problems/blob/75800e0904bc8c374a4cf8ad43a5f3d9971d6790/claims/X-heg-window21.md) · [penalty](pairwall.py) · [matched fits](curvature21.py) · [derivative checks](data/curvatureCheck.json)

## Why change training?

The extra short splines improve the signed estimate but concentrate fluctuations on close pairs. Matching the contact slope and limiting the change of log amplitude did not prevent these fluctuations. A log-amplitude wall limits a value. The kinetic energy is sensitive to a second derivative. Try to reduce the latter directly on synthetic examples while still training the variational energy on sampled configurations.

## Derivation in any dimension

Let $X=R/r_s$ and hold the center $c=(X_i+X_j)/2$ fixed. For $r=X_i-X_j$,

$$\Delta_i+\Delta_j=\tfrac12\Delta_c+2\Delta_r,\qquad T_r=-\frac{10^6}{Nr_s^2}\frac{\Delta_r\psi}{\psi}.$$

Energy units are µHa/e. At a fixed configuration with nonzero wavefunction let $O_a=\partial_a\log|\psi|$. The pair-relative contribution to the local energy derivative is
$$\partial_a T_r=-\frac{10^6}{Nr_s^2}\big(\Delta_r O_a+2\nabla_r\log|\psi|\cdot\nabla_r O_a\big).$$
Differentiate the discrete relative-coordinate kinetic estimator directly. With $X^\pm$ denoting shifts of the two particles by opposite half steps along a coordinate,
$$J_a=-\frac{10^6}{Nr_s^2 h^2}
\sum_{\nu,\pm}\frac{\psi(X^\pm)}{\psi(X)}\left[O_a(X^\pm)-O_a(X)\right].$$
Use **signed** ratios even if the stencil crosses a zero. This expression is exact for the discrete estimator where the derivatives exist and second-order accurate for the continuum derivative on smooth neighborhoods. It uses $2d$ shifted first-parameter derivatives instead of a full mixed Laplacian. Hold the pair choice fixed. In training $h=.004$ in scaled units, so the bohr shifts of each particle are $\pm .06$ at $r_s=30$.

Only the relative kinetic term is differentiated. The residual $e$ is the **full** local energy on each compressed example minus that iteration's median energy on the current training walkers. All other terms in the residual are held fixed in this model. Compression uses exactly the same 64 training examples per iteration as the original .3 amplitude wall, moving the nearest pair toward a uniform target in [.1,.8] without increasing its separation.

For each example store $\sqrt{w}J/250$ and $\sqrt{w}e/250$ with
$$ w=\left[1+(e/750)^2+\left(\frac{|\nabla_X\log|\psi||^2}{100N}\right)^2\right]^{-1}.$$
Take the five most recent sets of examples and carry the linear prediction from their original coefficients $\theta_i$ to the new iterate. The additional objective, in µHa/e, is
$$\frac{.25}{m}\sum_{i=1}^m w_i\left[\frac{e_i+J_i(\theta+\delta-\theta_i)}{250}\right]^2.$$
Freeze $w_i$ within this update. Stack the weighted rows after dividing by the trainer's column scales to form $R$, and denote the current prediction at zero step by $b$. The trainer minimizes a quadratic $v^TMv-2f^Tv$ in scaled parameters and total Hartree. Add $a R^T R$ to $M$ and subtract $a R^T b$ from $f$, where $a=.25 N\,10^{-6}/m$. This positive semidefinite contribution is a heuristic. No variational inequality or exact full-energy Jacobian is claimed. No measurement uses the compressed examples, the penalty, a clipped energy or a changed evaluator.

## Checks and exclusions

On $\psi=r_x\exp(\lambda |r|^2)$ the exact Laplacian ratio is $2\lambda(d+2)+4\lambda^2|r|^2$. Seven pairs per dimension include a sign-changing stencil. In 2D and 3D the largest relative error of the parameter derivative was below 9e−6 at .004 and dropped by a factor of four at .002. Symmetric parameter perturbations on twelve real compressed inputs gave relative vector errors 9.98e−7 and 5.99e−6 in the original and extended bases. Tests include conservation of the pair center, the sign of the linear term, a directional quadratic check, and an exact no-op at zero strength.

[Original-range refit](data/starCoarsetrain.json) and [extended-range refit](data/starFinetrain.json) each used 2,048 walkers, 60 Newton updates, initial burn 100, gradient guide .5, wall .3, fast .15 and clip .2. Starting archives and trainer hashes match restrained and regular, respectively. The new seeds were 21990701 and 21990702. Both finished. Combined cost was 1,182 s wall and 1.01 core hours, 741,920 KiB peak. Every fit is conditional on the single initial rounds fit.

The coarse pilot passed the final finite-difference test but missed the fixed .0001 µHa/e kinetic threshold on both the [log Hessian](data/starCoarsejax.json) (.00803) and [shifted contraction](data/starCoarsepole.json) (.000292). The latter's amplitude ratio at pilot 8 was .9999999957 at kinetic −55,336. Even a small denominator error matters there. Exclude it. **The intended equal-penalty comparison is unavailable.** An earlier original-range control and the frozen four-shell entry are available. Their comparisons confound range with regularization and training noise.

The extended refit passed the [pilot](data/starFinejax.json) at 1.51e−6 and the [shifted check](data/starFinepole.json) at 5.06e−7. In the separate build audit both refits agreed on all 64 signs, relative log amplitudes and gradients, but missed .01 µHa/e on artificial inputs. The largest native discrepancies were [.0465](data/starCoarsebuild.json) and [.9065](data/starFinebuild.json), the latter on a squeezed start. All 16 sampled points per model agreed to 3e−9. The [direct extreme check](extremes21.py) then tested 32 largest deviations, 16 largest gradients and 16 closest pairs in each original screen. The [starFine](data/starFineextreme.json) and [star](data/starextreme.json) banks supplied 57 and 60 distinct rows. No sign differences. The worst kinetic errors were 2.99e−7 and 2.17e−6 µHa/e. This does not resolve arbitrary clustered configurations.

## Screening results

Use first minus second in µHa/e. The common new draw is [starFinedraw0](data/starFinedraw0.json), seed 21990810. The signed correction uses Hermiticity as in [angle.md](angle.md). All comparisons here are correlated.

| Control minus starFine | Separate chains | Raw bridge | Signed | Uniform signed | Grid signed |
|---|---:|---:|---:|---:|---:|
| [star](data/curve0starts.json) | −.072 ± .262 | .451 ± .118 | .298 ± .028 | .311 ± .051 | .286 ± .024 |
| [restrained](data/curveOld0starts.json) | .187 ± .220 | .379 ± .099 | .265 ± .011 | .270 ± .014 | .261 ± .018 |

The [65,536-draw tail diagnostic](data/starFinedraw0tail.json) found Hill 3.095. Of the 65 largest deviations, 32 involved a distance below .6. These contributed 5.02% of local-energy variance. The variance was 631 (µHa/e)² versus 1,750 for star on its earlier screen. No tail fit proves finite variance. The angle estimator was −1.96 ± 2.23 on this comparison and is uninformative.
