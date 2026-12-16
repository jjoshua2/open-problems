# Two different cusp problems

The first is how to change density without distorting a starting state's correlations. The second is how to keep the physical wavefunction regular after a coordinate map. The energy comparisons use the old determinant and the first solution. The second solution has a separate contact test.

## Density transfer with a minimal monotone correction

Work in bohr. A 2D relative partial wave $R^\ell(1+\gamma R+\cdots)$ in the repulsive Coulomb problem cancels the singularity of $-\nabla_R^2+1/R$ when $(2\ell+1)\gamma=1$. Use $\ell=0,1$ for unlike and like spins respectively. See also the spin-resolved pair conditions in [Gori-Giorgi, Moroni and Bachelet](https://doi.org/10.1103/PhysRevB.70.115102). For fixed fractional coordinates the slope in box units must grow linearly with box size. Long waves motivate a different scaling.

Use $t=r_s'/r_s$ and keep the fractional backflow determinant fixed. For a dimensionless log-Jastrow U in the source box let C be a sum over pairs. Our rule is

$$U'=\sqrt t\,(U-C)+t C.$$

It has a composition law. The new C computed in the scaled box is $t C$, so applying two consecutive changes gives the same coefficients as their product, including for reverse steps. This holds for the specified homogeneous C and fixed particle count. The new state retains the fitted source information. A short-step Monte Carlo bridge changes the sampling measure, never the coefficients.

Use minimum-image separation R, $H=L/2$, $x=\min(R/H,1)$. The first [input](transfer.py) used $\gamma R(1-x)^{10}$. Its derivative changes sign at $x=1/11$. The [broad control](carrier.py) used $-\gamma H(1-x)^{11}/11$. It is monotone but spreads the change across many pairs. Both have the correct derivative at zero. A power scan, their average and intermediate weights are in [carrier.json](carrier.json). Both the reciprocal and base weights of the broad half-power change failed overlap at 26/30. At 21/30 it helped the base by $66.4\pm5.7$ µHa/e. The 2/3 exponent with the first primitive looked competitive there. A change of power alone failed the reciprocal overlap threshold at 26/30.

### Solving the shape problem exactly

Seek the smallest area-weighted integrated radial slope among monotone carrier polynomials in the available basis. Write

$$C(R)=-\gamma H\int_x^1 g(s)\,ds,\qquad g=(1-x)^2 f(x),\quad g(0)=1,\quad f\ge0.$$

The two powers at the boundary ensure C and its first two derivatives vanish at cutoff. In dimension d, minimize $\int_0^1 x^{d-1} g(x)\,dx$ for $\deg f\le2m$. This is a geometric criterion, not the variational energy. By the [Markov–Lukács interval representation, Theorem 2.2.3](https://mathweb.ucsd.edu/~njw/Teaching/Sp19_245C/LectureNotes_245C02.pdf), $f=p^2+x(1-x)q^2$ with degrees at most m and m−1. The q term can only increase the objective and does not affect the contact value. Choose $p(0)=1$. Orthogonality to every variation $x,x^2,\ldots,x^m$ leaves the unique shifted Jacobi polynomial

$$p_m(x)=P_m^{(d,2)}(1-2x)/\binom{m+d}{m}.$$

The minimum equals the integral with $p_m$ in place of $p_m^2$ by orthogonality to $p_m-1$. Integrating the shifted Rodrigues formula by parts m times gives

$$J_{\min}(d,m)=B(d,m+3)/\binom{m+d}{m}.$$

For this basis d=2, m=4, the maximal degree that fits. Thus

$$p_4=1-12x+45x^2-66x^3+33x^4,\qquad J_{\min}=1/840,\qquad C(0)=-\gamma H/30.$$

[Construction](kernel35.py) and [rational checks](degree.py) including dimensions 1–3, degrees m=0–10. The unitless polynomial is independent of spin, density and particle count. This is an application of classical orthogonal polynomials. We have not established priority for this application.

For fixed density, integrated slope per particle in a uniform continuum is proportional to $N J_{\min}$ if the cutoff is half the cell. As $J_{\min}\sim \Gamma(d)\Gamma(d+1)m^{-2d}$, a constant budget suggests $m\propto N^{1/(2d)}$ or a cutoff in units of spacing. These are hypotheses for larger cells. [Same-draw degree tests](degree.json) give little reason to raise m immediately. With reciprocal plus radial at 37/30, m=5 lost $0.86\pm0.14$ versus 4. At 26/30 m=3 saved $0.99\pm0.60$ but m=2 lost $13.91\pm2.22$. The 42 degree scan uses the flagged batch. The shorter radius control uses $H\sqrt{\min(1,21/N)}$. It did not consistently help. The gradient objective does not supply a system-size-independent energy guarantee.

## Where the apparent exponent comes from

Use the [mixed study notation and fractional energy identity](../HEG2D-mixed/THEORY.md). For a corner let $w_i$ be normalized importance weights, $e_i$ the integration-by-parts energy, $l_i$ log unnormalized weight. Dot denotes differentiation by $\log r_s$. Then

$$\dot E=\langle\dot e\rangle+\mathrm{Cov}(e,\dot l),\qquad
\alpha=-\frac{\dot E_{10}+\dot E_{01}-\dot E_{11}-\dot E_{00}}{I}.$$

Under an additional input log-amplitude variation h, $\dot l=2h$ and the linear change of the integrand in this representation is

$$\dot e_h=2s\left[(u+b\nabla A)^T B-u^T\right]\nabla h,\qquad B=J^{-1}J^{-T},\quad s=10^6/(2NL^2).$$

The density path above has $h=(U+C)/2$ in the current box. For a finite input change F add $s\nabla F^T B\nabla F$ to the same expression with h replaced by F and use log shift $2F$. These formulas assume fixed fractional nodes, periodic integration by parts and a regular invertible map. The source kinetic and Coulomb terms rescale as $t^{-2}$ and $t^{-1}$. The outer amplitude scales as $\sqrt t$ with a simultaneous change of soft width in spacing units by $t^{-1/4}$. [tangent.py](tangent.py) differentiates both, using a symmetric width difference. [derivative_check.py](derivative_check.py) compares all three input paths and all four derivatives to direct finite changes on 32 configurations at each 15 anchor. Maximum discrepancy was below 0.000007 µHa/e per log unit.

The interpolated anchor defines another local path with $\dot U=1.5(U_{20}-U_{10})$ in fractional units. Its separately differentiated determinant contribution uses a centered step of 0.0001 in [nodes.py](nodes.py). The interpolation measures this particular path, not the response of a true optimum.

| Local exponent or increment | 21/15 | 26/15 |
|---|---:|---:|
| Frozen fractional state, actual width | 1.169 ± .028 | 1.157 ± .032 |
| Increment from half radial Jastrow | +.093 | +.036 |
| Increment from half charge Jastrow | +.025 | +.050 |
| Square-root law plus minimal carrier | 1.287 ± .048 | 1.240 ± .055 |
| RPA derivative through k rs = 8 | 1.292 ± .057 | 1.286 ± .063 |
| Interpolated Jastrow | 1.299 ± .053 | 1.317 ± .065 |
| Additional determinant response | +.0014 ± .0020 | −.0043 ± .0055 |
| Full interpolation | 1.300 ± .053 | 1.313 ± .065 |

See [all directions](slope.json), [21](nodes21.json), [26](nodes26.json) and [path sensitivities](paths.json). Errors are correlated. At 35 on the minimal path the slopes were 1.336 ± .032 and 1.356 ± .070. The imbalanced 21+5 anchor gave 1.402 ± .049. At 42/1 the square-root direction gave 1.164. There is no proof of an exact power law.

For a physically motivated alternative, start from [Kwon, Ceperley and Martin, Eq. 5](https://people.physics.illinois.edu/Ceperley/papers/079.pdf). In Hartree units define $z=8\pi n_e/k^3$ with $n_e=N/L^2$. For a fractional Fourier mode the log-Jastrow coefficient of $|\rho_k|^2-N$ in a half-space sum is $-(\sqrt{S_0^{-2}+z}-S_0^{-1})/(2N)$. Since $z\propto r_s$, its logarithmic density response relative to itself is $(1+1/\sqrt{1+z S_0^2})/2$. This interpolates from one at weak coupling to one half at strong coupling. [base.py](base.py) uses actual shell overlap for $S_0$ and differentiates the coefficient. Results depend on cutoff, e.g. 21/15 gave 1.376, 1.349 and 1.292 at 2,4,8. An unscreened zero-energy pair tangent $\sqrt R\,I_{2\ell+1}(2\sqrt R)/I_{2\ell}(2\sqrt R)$ on the periodic chord overshot both interpolation centers at 15. Neither is a full state here.

## Why individual costs are harder

For an infinitesimal forward map $y=x+dD(x)$ the fixed-output log-wavefunction directions are $O_d=-D\cdot u$ and $O_b=A$. Center each under the initial squared state. Their covariance is the real wavefunction metric. This probes a first-order direction at zero duration, not the energy Hessian at the finite corners. [Measurements](overlap.json) show correlations −.975 and −.957 at 21/15 and 26/15. The variance of their sum is only 2.94% and 4.75% of the sum of variances. The same ratios were 3.6% at 37/30 and 4.5% on the 42/30 follow-up. At 42/1 it was 14.9%.

Changing only the input tangent from the positive carrier to the minimal one at 26/15 moves $\dot M$ by $+253.5\pm8.9$ and $\dot A$ by $-246.9\pm6.6$, while $\dot I$ moves by $-0.3\pm3.1$ and $\dot G$ by $+6.4\pm11.0$. The paired derivatives use the same rows. In a local quadratic expansion the mixed difference removes the two first derivatives exactly, while the gain along the diagonal responds to the much smaller combined direction. This suggests a reason for the cancellation. The metric alone cannot predict a finite energy. The effect is weaker on the poor 26/30 positive-carrier state.

## Restoring the physical contact condition

After motion a radial input cusp is at the preimage distance. A regular, permutation-equivariant map has $R_x=|J_{\rm rel}^{-1}\hat e| R_y+o(R_y)$ along physical direction $\hat e$. Add $C_w(y)-C_w(x)$ using a periodic chord $R=L\|\sin(\pi(x_i-x_j))\|/\pi$ and pair primitive $\gamma R\exp[-(R/w)^2]$ with $w=r_s/4$. This replaces the leading radial term. It does not repair the determinant.

At a like-spin coincidence the input backflow relative coordinate includes $2\eta_\parallel'(0)|\delta|\delta$ in addition to its linear part in pair vector $\delta$. This contributes an unwanted linear term to the log after division by the leading antisymmetric zero. The [López Ríos et al. backflow paper, Appendix A and discussion of Fig. 3](https://arxiv.org/pdf/0801.0518) explicitly requires zero parallel derivative. Our original input slopes were −0.01766 and −0.00927 at 21/15 and 26/15. To fix it locally use

$$\eta^*_\parallel(R)=\eta_\parallel(R)-\eta_\parallel'(0) R(1-R/a)_+^3,\qquad a=0.08r_s.$$

Here R is the input minimum-image distance. The patch and its first two derivatives vanish at the cutoff. The scale is a chosen diagnostic range, not an optimized constant. Combine it with the output radial correction. For smooth spectator terms and a nonvanishing leading partial wave the remaining log slope is $\gamma$. Opposite-spin smooth directional terms cancel on averaging opposite directions. The patch can change nodes. No energy in this directory uses this new backflow.

[Physical-output tests](true_cusp.json) put a pair symmetrically about a center with all other particles held fixed. Use six spectator environments and four directions each, two signs and four radii. Average the two log magnitudes, subtract $\ell\log R$, and extrapolate adjacent secants with radii h, 2h, 4h to zero, comparing 2h, 4h, 8h as a refinement check. The median absolute slope errors were

| Cell and spin | Original reciprocal | Radial only | Radial and backflow |
|---|---:|---:|---:|
| 21/15 like | .00894 | .02359 | 3.51e−7 |
| 26/15 like | .01278 | .02224 | 6.21e−7 |
| 26/15 unlike | .06096 | 2.74e−8 | 2.74e−8 |
| 42/1 like | .02617 | .00436 | 6.27e−7 |
| 42/1 unlike | .06449 | 6.11e−7 | 6.11e−7 |

Maximum final error across these 120 direction/environment probes was 1.41e−5. These are deterministic probes of the local condition. [true_cusp.py](true_cusp.py) exposes build(instance) for the repaired plain state, with JAX x64. [smooth_check.py](smooth_check.py) checks off-support equality, translation, same-spin sign and compression.

### Where the energy came from

Write the outer radial fix as a narrow core with $w=0.08r_s$ and the difference of the quarter and narrow functions. That difference has **zero slope at contact**. At 26/15 the quarter, core alone and difference alone saved 8.604, 0.000 and 8.603 µHa/e on reciprocal. The unlike-spin-only quarter saved 7.64, while a monotone error-function primitive with the same contact slope lost 2.98. The minimum input chord was 0.274 spacings in these 1,920 retained configurations. At 26/23 one configuration had a pair closer than a quarter spacing. Adding the narrow core to the shell there saved $0.159\pm0.159$. At 42/1 there were 52 configurations within the core. The quarter **lost** $347\pm59$ while the core added to the shell saved $21\pm8$. On spectral at 26/30 with the original input the quarter lost $2.82\pm0.90$. The correction's value at ordinary pair distances drives the demonstrated savings. The rare-event contribution at low density remains poorly measured. [Ablations](cusp.json) · [core and shell](shell.json) · [distance counts](overlap.json).
