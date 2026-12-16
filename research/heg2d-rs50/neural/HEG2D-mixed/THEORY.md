# What the mixed difference measures

Write $x$ for fractional positions, $y=T_d(x)$, $J=DT_d$, $u=\nabla\log|\Psi_0|$, $q=\nabla A$, $l=\log|\det J|$, $B=J^{-1}J^{-T}$ and $s=10^6/(2NL^2)$. The physical wavefunction satisfies $\Psi(y)=\Psi_0(x)e^{bA(x)}$. All gradients in this note use box coordinates. The map and amplitude are exactly those in [the previous response study](../HEG2D-response). Normalized sample weights are proportional to $e^{l+2bA}$ on starting draws.

## An exact split on the stored draws

Integrate the squared physical gradient and subtract the integral of the divergence of $|\Psi_0|^2 e^{l+2bA} u$. The per-draw integrand in µHa/e becomes

$$
e_d(b) = e_0+\Delta V_d+s\left[u^T(B-I)u-u^T\nabla l\right]
+2bs u^T(B-I)q + b^2s q^TBq.
$$

Here $e_0$ is the starting local energy and $\Delta V_d$ is the change of **bare** Coulomb energy per electron including the unit conversion. The background cancels. Call the intercept $c_d$ and the remaining coefficients $m_d,k_d$. The change of variable and integration by parts assume a regular invertible map, periodic boundary conditions and vanishing surface terms. The discrete ratio calculations below are algebraic.

With angle brackets denoting the normalized average, its amplitude derivative is

$$
\partial_b E=\langle m_d+2bk_d\rangle+2\operatorname{Cov}(e_d,A).
$$

The observed $I$ is the integral over $b$ of this derivative at short duration minus the derivative at long duration. No continuously interpolated map is needed. For an exact implementation define $w_0,w_1$ normalized at $b=1/2,1$, $\bar w=(w_0+w_1)/2$ and $\Delta w=w_1-w_0$. Apply the symmetric product difference to each duration

$$
E(d,1)-E(d,1/2)=\sum_i\bar w_i(m_i/2+3k_i/4)
+\sum_i\Delta w_i(c_i+3m_i/4+5k_i/8).
$$

Subtract long from short. [split_terms.py](split_terms.py) checks the identity and [mechanism.json](mechanism.json) retains chain-jackknife errors on the parts. The terms are correlated. Their uncertainties should never be added in quadrature.

| Contribution to I | 21/15 | 26/15 | 21/40 |
|---|---:|---:|---:|
| Explicit linear kinetic | 57.45 | 58.88 | 17.06 |
| Explicit quadratic kinetic | 16.45 | 16.32 | 4.45 |
| Weight shift acting on linear and quadratic | −6.49 | −6.74 | −2.36 |
| Weight shift on starting local energy | 0.39 | 0.46 | −0.19 |
| Weight shift on potential change | 43.74 | 43.96 | 12.46 |
| Weight shift on metric change | −1.64 | −4.75 | −3.63 |
| Weight shift on log-Jacobian gradient | −20.96 | −20.35 | −3.84 |
| **Total** | **88.94** | **87.77** | **23.96** |

Replacing only the two log Jacobians in the weights by their common midpoint changed I by less than 0.35 in each of these three cells. The divergence contribution is large. This diagnostic does not justify dropping either Jacobian. These allocations depend on the estimator used.

## Density homogeneity and the missing exponent

Let $t=r_s'/r_s$ at fixed N, fractional starting state and coordinates. Then $L'=tL$, $s'=s/t^2$, $\tau'=t^{3/2}\tau$, $\kappa'=t^{1/2}\kappa$. The six-scale map, its derivative and determinant are unchanged. Holding the ratio of soft-core width to spacing fixed gives $A'=\sqrt{t}A$, with the same scaling for $q$. Thus at a fixed duration, writing $T,V$ for the kinetic and potential parts of the intercept at the original density,

$$
E_t(d,b)=\frac{\sum_i e^{l_i+2b\sqrt{t} A_i}
(t^{-2} T_i+t^{-1}V_i+b t^{-3/2}m_i+b^2t^{-1}k_i)}
{\sum_i e^{l_i+2b\sqrt{t} A_i}}.
$$

The actual core in units of spacing shrinks by $t^{-1/4}$. [slope.py](slope.py) evaluates the formula at $t=\exp(\pm0.001)$ and reruns with the corresponding core and its gradient. The original local energy is separated using each draw's physical potential. Reusing the starting state at a different density is a differential diagnostic. Its input cusp need not remain optimal away from the reference.

| System | Exponent at fixed core/spacing | Additional effect of width | Frozen-state exponent with actual core |
|---|---:|---:|---:|
| 21/40 | 1.168 | −0.002 | 1.166 ± 0.019 |
| 21/15 | 1.187 | −0.018 | 1.169 ± 0.028 |
| 26/15 | 1.178 | −0.021 | 1.157 ± 0.032 |
| 42/5 | 1.341 | −0.072 | 1.269 ± 0.053 |
| 42/1 | 1.274 | −0.131 | 1.143 ± 0.079 |

These are local derivatives $-d\log I/d\log r_s$ with chain-jackknife errors. In particular, the core moves the slope *down* at 15. A 4/3 power cannot be inferred from the dimensional factors alone. A family of fitted starting states changes both $u,e_0$ and the distribution. The difference from 4/3 measures the missing slope if that empirical law is taken literally. It is not an isolated measurement of a structure-factor contribution. At fixed scaled wavevector the long-wavelength 2D structure factor also needs care. The $k^{3/2}$ asymptote in [Drummond et al., Sec. VII](https://arxiv.org/pdf/0806.0957) concerns wavevector, not this density derivative.

**Crossover hypothesis.** Use $x=10/r_s$. The explicit linear and quadratic energy coefficients suggest powers 3/2 and 1. As a simple interpolation of inverse response scales, try $1/I=(x^{-3/2}+B x^{-1})/C$. This is a model assumption. It gives

$$
I=\frac{C x^{3/2}}{1+B\sqrt{x}},\qquad
\alpha=1+\frac{1}{2(1+B\sqrt{x})}.
$$

The slope passes through 4/3 when $B\sqrt{x}=1/2$, near $r_s=19.31$ for the locked $B=0.694804$. This explains how an apparent exponent can occur over a finite range. The calculation does not establish that inverse responses add or that either asymptote is correct. The competing fitted power and crossover have two parameters each. [forecast.py](forecast.py) fits by propagated measurement error on both old chain halves and does not include between-model dispersion.

## A second kinetic estimator

Let $\phi(y)=\Psi_0(T_d^{-1}y)$. Integration by parts on the **outer** amplitude alone gives the identity

$$
\int |\nabla_y(\phi e^{bA})|^2
=\int e^{2bA}\left[-\phi\Delta_y\phi+b^2\phi^2 |\nabla_y A|^2\right].
$$

In this representation the explicit linear coefficient vanishes. The same physics appears through the weights and changed local energy. With $W=\nabla^2\log|\Psi_0|+uu^T$ the kinetic change of the mapped base is $-s[(B-I):W+u\cdot\Delta_y x]$. For step $j$ with Jacobian $J_j$, propagate the gradient $u_{j+1}=J_j^{-T}u_j$ forward. Starting at identity, propagate $B_j=J_j^{-1}B_{j+1}J_j^{-T}$ backward. Twice differentiating the inverse gives

$$
-u\cdot\Delta_y x=\sum_j B_j : \nabla^2(u_{j+1}\cdot D)/8,
$$

where the vector inside each derivative is held fixed. [local.py](local.py) uses JAX for the starting Hessian and the analytic field derivatives. [Independent signed finite differences](laplace_test.json) inverted the map on every coordinate probe for one configuration each at 21/40, 42/1 and 26/15. The largest absolute discrepancy after Richardson extrapolation was 0.0073 µHa/e. At simple determinant nodes $W=\nabla^2\Psi_0/\Psi_0$ can remove a squared-score singularity. This does not guarantee lower variance. [Paired estimates](local.json) show worse precision at 15 and 40 and better precision at 42/1. Do not count estimates on the same draws as replicates.

## Which constraints and approximations matter?

For vector features F, let $T=M+2Ka_0$, $F_c=F-\langle F\rangle$, and $X=\langle F_c T^T\rangle$. Differentiating the empirical weighted objective twice gives

$$
\nabla^2 E=2\langle K\rangle+2(X+X^T)+4\langle(e-E)F_c F_c^T\rangle.
$$

[approximation.py](approximation.py) checks directional finite differences on all 29 archived pilots. The ratio of exact curvature to the bare kinetic prediction along the chosen step ranged from 0.87 to 1.15 on plain pilots and 0.44 to 0.87 on neural pilots. The unconstrained regularized update had a negative eigenvalue of the motion matrix on **all 15** neural rows, sharing three ensembles. Requiring positive semidefiniteness pushes directions to the boundary. Dropping the smaller eigenvalue of the constrained result cost 148 ± 26 and 118 ± 24 on the two plain cells at 5. This is truncation, not a reoptimized rank-one fit. See [curvature.json](curvature.json) for the zero, two-feature and full controls. For related Hessian estimators see [Umrigar and Filippi](https://arxiv.org/abs/cond-mat/0412634).

A cheap alternative to a dense spectral solve uses $v=(I/2+4H)D$ and $C=I+16H^2$. Maximize $2v^Tw-w^TCw$ over $w=t v$ instead of all vectors. Then

$$
0\le (v^Tv)^2/(v^TCv)\le v^TC^{-1}v\le 5 D^TD/4.
$$

Define zero at $v=0$. Two strain-vector products suffice for the scalar. The envelope theorem gives the gradient from $2t\,d(v^Tv)-t^2d(v^TCv)$ at $t=v^Tv/(v^TCv)$. This let us use the archived moments through fourth order without a new draw. In [12 retrospective comparisons](rayleigh.json) the change versus the exact spectral form ranged from −0.54 ± 0.15 to +0.47 ± 0.11. The sign bound survives. This is a possible speed approximation with no end-to-end timing claim. The determinant and map still have dense operations. A global ratio also need not be additive on disconnected subsystems. Stress testing and a block-local version should precede any use in a candidate.
