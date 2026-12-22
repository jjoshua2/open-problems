# A variational coefficient and three interacting radial fields

[Low-wavevector phase tests](phase.md) · [Portable implementation](portable.py) · [Weights](weights.json) · [Replay](replay.sh) · [Numerical records](data/)

The most useful change was to allow products between the existing Gaussian, its width derivative and a smoothed Padé vector. These fixed-node internal VMC estimates are in µHa/e. Savings are positive. The errors are chain jackknifes conditional on the trial and exclude model search, incomplete mixing and code errors.

| Cell | New trial | Previous reference | Saving on reference chains | Saving on new chains | Direct new energy |
|---|---|---|---:|---:|---:|
| Square 74/30 | [mixS74](data/mixS74.json) | P30S74 | [0.997 ± 0.057](data/pairpilotS74.json) | [0.871 ± 0.069](data/pairmixS74.json) | −31905.74 ± 1.53 |
| Square 114/30 | [mixS114](data/mixS114.json) | P30S114 | [0.842 ± 0.052](data/pairguideS114.json) | [0.770 ± 0.054](data/pairmixS114.json) | −31894.43 ± 0.97 |
| Cube 54/90 | [mixB90](data/mixB90.json) | profileB90 | [0.108 ± 0.026](data/pairpilotB90.json) | [0.072 ± 0.025](data/pairmixB90.json) | −8464.38 ± 0.50 |

The second [114 reference stream](data/pairguide2S114.json) gives 0.859 ± 0.079. The 114 reference streams predate model selection. Reverse samples were generated after selection. The paired estimator compares both functions on each common bank with the gradient correction below. Subtracting independent absolute energies is much less precise and even reverses the point ordering at 74 and 54 compared with earlier runs. All three new runs have start, time and kinetic splits below two estimated errors. The previous 114 ordinary kinetic warnings stand. These are candidates for independent verification.

## Which interaction mattered?

Define $t=t_6$, $\mathbf s=\nabla t$, $r=\sqrt{2t+0.30^2}$ in scaled coordinates. The three vector channels are

$$
G=\mathbf s e^{-2t},\quad R=2tG,\quad P=\frac{\mathbf s}{r}\left(\frac{3.5}{1+2.5r}\right)^2.
$$

Here $R$ is exactly the derivative of $\mathbf s e^{-2t/\sigma^2}$ with respect to $\log \sigma^2$ at unit width. For channel indices $a,b$ use

$$
Z_{ab}=\sum_i\left[(\sum_j h_{ij}^a)\cdot(\sum_k h_{ik}^b)-\sum_j h_{ij}^a\cdot h_{ij}^b\right].
$$

Include $\mathrm{tr}(W Z)$ inside the existing final asinh with refitted earlier features and charge modes. The off-diagonal entries in [weights](weights.json) are half the corresponding single cross-feature coefficient. A bilinear term tests how the field due to short bonds projects onto the field due to more distant bonds around the same particle. A single squared radial function constrains $W$ to rank one. Removing that restriction lets these correlations have different signs.

Savings against the **matched refit** of the diagonal G and P model on the original eight held-out chains follow. Every row includes nuisance refitting. [74](data/fitS74.json) · [114](data/fitS114.json) · [54](data/fitB90.json)

| Change | 74/30 | 114/30 | 54/90 |
|---|---:|---:|---:|
| Replace G with R | −1.709 ± .178 | −1.549 ± .161 | −.383 ± .049 |
| Add R squared | .154 ± .036 | .089 ± .028 | .004 ± .006 |
| Add width 1.3 squared | .316 ± .053 | .237 ± .038 | −.002 ± .006 |
| Extend charge cutoff 4.5 to 5.6 alone | −.001 ± .062 | .133 ± .038 | −.007 ± .025 |
| Three fields with cross terms, 4.5 | .723 ± .073 | .465 ± .062 | .116 ± .024 |
| Three fields with cross terms, 5.6 | .759 ± .081 | .617 ± .072 | .109 ± .033 |

Keep 4.5 in the cube. Either cutoff looks viable at 74. The coefficient records use 5.6 for both squares. Direct tests of the sharper 3D cores gave [−8465.36 ± .39 at .05](data/dirP05B90.json) and [−8465.82 ± .53 at .15](data/dirP15B90.json). On their own endpoint samples the respective paired savings against .30 were [−.003 ± .008](data/pairdirP05B90.json) and [+.006 ± .009](data/pairdirP15B90.json). The small-cube preference did not transfer.

## Derive the coefficient from the Hamiltonian

Write $x=r/r_s$ and $K=10^6/(2 N r_s^2)$ for energy per electron. Start with a reference real wavefunction $\psi$ and its local energy $E_L$. A positive relative amplitude $e^u$ preserves nodes. Integration by parts in the periodic cell cancels the mixed derivative of $\psi$ against the drift term, giving

$$
E = \langle L\rangle_w,\qquad
L=E_L+K|\nabla u|^2,\qquad w\propto e^{2u}|\psi|^2 .
$$

The same identity applies in either dimension. In the [implementation](coeff.py), $u=\operatorname{asinh}(Y+\lambda Z)-\operatorname{asinh}(X)$. $X$ is the old raw layer. $Y$ and $Z$ include the profiled response of the nuisance columns. At the old state form $O_i=\partial_i \log|\psi|$, $b_i=\mathrm{cov}(E_L,O_i)$ and $G_{ij}=K\langle\nabla O_i\cdot\nabla O_j\rangle$. For the local quadratic model with a single new coordinate, solving for the other coefficients $a$ gives

$$
a=-G_{aa}^{-1}(b_a+G_{a\lambda}\lambda),\qquad
\lambda_{\rm quad}=-\frac{b_\lambda-G_{\lambda a}G_{aa}^{-1}b_a}{G_{\lambda\lambda}-G_{\lambda a}G_{aa}^{-1}G_{a\lambda}} .
$$

Use the actual residual gradient if the base features changed. We add 0.012 times the nuisance diagonal as in the parent fit and use only the affine line from the first equation. The metric approximation drops energy covariances. At the original state the exact half Hessian adds $\mathrm{cov}(E_L,2\tilde O_i\tilde O_j+\partial_{ij}\log|\psi|)$ with centered scores. Replacing the full metric by that matrix at the old wavefunction did not improve mean coefficient accuracy on this test.

For the nonlinear line let $O=\partial_\lambda u$, $o=O-\langle O\rangle_w$, $Q=\partial_\lambda^2u$, $s=\langle o^2\rangle_w$, $g=\nabla u$, $J=K g\cdot\nabla O$ and $D=K\langle|\nabla O|^2\rangle_w$. All expectations below are at the current point. In the two-state span $\psi e^u(1+\delta o)$ the energy change is exactly

$$
\frac{2b\delta+a\delta^2}{1+s\delta^2},\quad
b=\mathrm{cov}(O,L)+\langle J\rangle,\quad
a=D+\mathrm{cov}(o^2,L)+2\langle oJ\rangle .
$$

Minimizing the quotient gives the lower-energy root, for nonzero $b$,

$$
\boxed{\delta_R=\frac{-2b}{a+\sqrt{a^2+4sb^2}}}.
$$

Use the number as a step in the original positive nonlinear amplitude. The linear trial itself can introduce zeros. Differentiating the normalized energy gives $E'/2=b$ and

$$
E''/2=h=D+\mathrm{cov}(2o^2+Q,L)+4\langle oJ\rangle+K\langle g\cdot\nabla Q\rangle .
$$

Starting at zero, use $\lambda_R=\delta_R$ then $\lambda_* \simeq \lambda_R-b(\lambda_R)/h(\lambda_R)$. Check positive curvature and overlap before accepting. In a degenerate or weak-overlap problem bracket the energy and refresh the samples. Only the six gradient inner products of $X,Y,Z$ and their values are needed per sample after projection.

| Diagonal P30 profile | Ritz | Corrected | Numerical minimum on same training bank | Local root from fresh mixed chains |
|---|---:|---:|---:|---:|
| 74/30 | .44102 | .44801 | .44802 | .421 ± .010 |
| 114/30 | .42404 | .43714 | .43717 | .454 ± .015 |
| 54/90 | .28890 | .28667 | .28667 | .335 ± .014 |

Across [54 related profiles](data/accuracy.json) the largest solver difference was 0.000064. The last column uses a separate Newton estimate on the same frozen line. The discrepancies there are much larger. The 3D slope in particular indicates sampling or fitting error. The Hamiltonian supplies a common estimator. A scalar independent of the state cannot be inferred from this, since even rescaling $h$ by $c$ rescales a diagonal coefficient by $c^{-2}$. With cross fields the optimum can move substantially again. The mixed model changes the coefficient of P squared to .226, .203 and −.0075 on the training banks.

[Fresh slope tests](station.py) on [74](data/stationS74.json), [114](data/stationS114.json) and [54](data/stationB90.json) probe the same directions. At 74 the original validation correction actually lost .016 ± .005 on new mixed chains. At 54 the new mixed chains favored moving from −.0075 toward .110 ± .025. At 114 they favored .262 ± .032. We therefore also sampled the candidates defined by the old validation slope in the latter two cells. That validation set is now tuning data for those candidates.

| Trial after the score update | Final $\lambda$ | Direct energy | Paired saving vs previous reference | Extra saving vs initial mixture |
|---|---:|---:|---:|---:|
| [slopeS114](data/slopeS114.json) | .27603 | −31894.95 ± 1.10 | [.908 ± .059](data/pairslopeS114.json) | .0146 ± .0129 |
| [slopeB90](data/slopeB90.json) | .12361 | −8464.86 ± .43 | [.119 ± .012](data/pairslopeB90.json) | .0154 ± .0095 |

Those two rows use only the independent stepped endpoint. In the forward direction we obtain .857 ± .046 and .876 ± .071 at 114, and .129 ± .016 at 54. To keep the estimate simple, take the arithmetic mean of the first forward and new reverse result with independent errors added in quadrature and divided by two. That gives .934 ± .045 at 74 for mixS74, .883 ± .037 at 114 for slopeS114 and .124 ± .010 at 54 for slopeB90. These errors are conditional, especially since trial selection reused earlier samples. The kinetic, time and start differences are within two errors. The extra step is weak individually. The safer inference is that the mixed family improved energy. The apparent sign of the bare 3D diagonal coefficient at the first fit is unreliable.

## Sampling at zeros

For the guide proportional to $(c+T)|\psi|^2$ with $T=K|\nabla\log|\psi||^2$, weight the sample by $1/(c+T)$. The Metropolis correction accounts for both proposal drifts and the guide-density ratio. The [new build](guide_transfer.py) reads $c$ and a pilot kinetic scale $\mu$ separately in both dimensions. The drift multiplier is $\min(1,(c+\mu)/(c+T))$. We use $0.2\mu$ as a starting value for $c$.

The pilot differential kinetic mean in 54/90 was 637.87. With $c=90$, replacing $\mu=446$ by 637.87 raised observed acceptance from [34.1%](data/altB90.json) to [62.6%](data/matchedB90.json). At $c=127.57$ it was [63.1%](data/pilotB90.json) with 97.4% weight ESS. The fraction of consecutive saves differing in sign was .00775 in this pilot versus .00221 in the ordinary reference. Sign changes are a proxy. The [chain variance ratios](data/diagnose.json) show no uniform gain in energy precision.

For independent draws the self-normalized estimator of $A$ has asymptotic variance per draw

$$
(c+\langle T\rangle)\left\langle\frac{(A-\langle A\rangle)^2}{c+T}\right\rangle
$$

where the expectations use $|\psi|^2$. Its derivative is $\langle(A-\langle A\rangle)^2(T-\langle T\rangle)/(c+T)^2\rangle$. An optimum depends on the observable and autocorrelation. The [pilot grid](diagnose.py) is nearly flat for energy. At a generic simple node $\psi=ad+O(d^2)$ the differential local kinetic term can have a $1/d$ pole, while $T$ has a $1/d^2$ pole. Missing large $T$ events can cause a typical positive kinetic discrepancy. The ordinary equilibrium mean remains unbiased, and fitting a tail above 10,000 does not establish its magnitude near 3,000.

## Reproduction and use

From research/heg-periodic-fields, run `bash lowq/replay.sh --parents` in a disposable checkout to regenerate older banks too. The default uses the previous compiled libraries and samples. Individual stages ran here, including fresh sampling. A clean rebuild from scratch, JAX and official verification remain outstanding. Use Python with NumPy and SciPy, C++17 and OpenMP. For the portable functions set `PYTHONPATH=lowq:spinfit:spectra:joint:response:exchange`.

```python
from portable import make_square, factor, weights, Cache
f74 = make_square(74)
f114 = make_square(114, stepped=True)
sign, logabs = f114(X114)  # Cartesian bohr, up block first
extra = factor(weights("slopeB90"))(X54.reshape(54, 3) / 90)
```

The complete squares use the Gaussian parent. In 3D add the last factor once to the same Gaussian plus backflow parent as [profileB90](../spinfit/README.md). Remove its old final multiplier. Full native vectors are in the linked trial records and require the [mixed build](mixed.py). The portable cache updates only the outer layer. For $M$ Fourier representatives its cost is $O(N+M)$ per move, separate from determinant work. The symmetric mixed form uses $\Delta G^T W(2G+\Delta G)$ and the corresponding diagonal subtraction. [Verification](data/portable.json) includes 180 accepted/rejected proposals per case, square permutation and boundary checks, native logs within $5\times10^{-12}$ and cache errors below $2.3\times10^{-13}$. The native gradient and kinetic trace checks are in each trial JSON. The original profile JSON uses feature order from the corresponding cols file. Paired reports give positive savings relative to the earlier reference under vsPrevious and relative to the matched diagonal refit under vsP30.
