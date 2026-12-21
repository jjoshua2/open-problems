# What sets the spin coefficient?

The origin of the sign is experimentally identifiable within this family. Swapping only the **spin-dependent radial Jastrow** reverses the preferred direction for every choice of the charge Jastrow and backflow. An energy-independent projection estimates a change of +3.19. The eight fresh simulations give **+3.175 ± .118**. The absolute optimum still needs the energy response of a reference state.

[Optimized 74/30 patch](star_patch.py) · [2D transfer rule](transfer.py) · [54-electron evaluator](state54.py) · [Numerical summary](data/summary.json) · [Reproduce](replay.sh) · [Previous transfer work](../stiffness/README.md)

## The eight-way test at 74/30

A is the [transferred parent](../stiffness/sweep.py). B is the underlying [PR 78 parameter set](../melt/pr78.npz). These are the bare parent functions, before adding the higher correlations or shadow transformations. We crossed the charge half-sum plus Fourier terms, the entire backflow, and the spin half-difference. Each uses its own cutoff, including in hybrids. All eight cases use 16 fresh chains of 768 retained points, stride 6 after 2,304 warmup steps. Signs below refer to adding $t F$ to log amplitude, with exactly the [previous direction](../stiffness/spin_patch.py).

| Charge | Backflow | Optimal $t$ with spin A | Optimal $t$ with spin B |
|---|---|---:|---:|
| A | A | −1.416 ± .125 | +1.514 ± .148 |
| A | B | −1.791 ± .186 | +1.673 ± .174 |
| B | A | −1.554 ± .177 | +1.497 ± .162 |
| B | B | −1.676 ± .154 | +1.580 ± .194 |

[Local stationary roots](data/response.json) have ESS fractions .80–.87. Equal-weight main effects for changing A to B are −.033 ± .118 for charge, −.064 ± .118 for backflow, +3.175 ± .118 for spin. Errors are one chain-based sampling SE, conditional on the state definitions. Interactions and other models can differ. Across the original B sequence, the optimal step is +1.580 bare, +1.279 with the earlier local model, +.908 compact and +.336 ± .154 star. This last residual is uncertain. The sign reversal already exists before adding the optimized corrections.

### Predict the shift before scoring energies

For two log amplitudes on common nodes differing by $U$, the kinetic cost of a residual $U+\delta t F$ is proportional to $\langle|\nabla U+\delta t\nabla F|^2\rangle$. Orthogonal projection therefore predicts

$$
\Delta t_{\rm kin}=-\frac{\langle\nabla F\cdot\nabla U\rangle}{\langle|\nabla F|^2\rangle}.
$$

If $U=-aF+\mathrm{constant}$ the two families are identical after the exact shift $t_B=t_A+a$. This explains why no universal scalar depending only on dimension and density can predict even the sign for arbitrary parents. For a general $U$, the displayed projection is the first approximation, not an identity for the energy optimum.

For the pure spin swap, $U$ is the sum of pair signs times $u_{s,B}-u_{s,A}$. Dropping cross-bond terms and using the isotropic uniform pair measure gives **+3.408** by radial quadrature alone. Using the actual gradients with each endpoint measure and averaging gives **+3.192**. This is a retrospective test of a relative prediction. The agreement is more precise than we can expect in general. The [individual projections](data/swap.json) explain only 63–67% of the squared gradient norm, and the reciprocal energy reweights for the entire swap have poor overlap. The table uses separate walks.

There is a second physics contribution. If $E_A$ is the local energy on A, the half-slope on B equals

$$
 b_B=\operatorname{cov}_B(E_A,F)
 +K\operatorname{cov}_B(|\nabla U|^2,F)
 +K\langle\nabla U\cdot\nabla F\rangle_B.
$$

This is exact by integration by parts for a positive multiplier on fixed nodes. The probability measure changes as well as the gradient. On star74 the three terms relative to the B parent are −2.078, −.047 and +1.626 µHa/e, leaving −.499 ± .238. The explicit gradient overlap has already consumed most of the positive step available to the earlier state.

## Absolute prediction from a single small reference cell

Use scaled positions and energy in µHa/e. At a reference $r=r_s$, put $K=5\,10^5/(Nr^2)$, $Q=K|\nabla F|^2$, $E=E_L$ of the bare state and $Z=E+t^2Q$. Let brackets with subscript $t$ reweight by $\exp(2tF)$. Integration by parts on the bare state gives the exact energy $\langle Z\rangle_t$. The optimum along the positive multiplier solves

$$
 b(t)=t\langle Q\rangle_t+\operatorname{cov}_t(F,Z)=0,
\quad M=\partial_t b=\langle Q+4t\delta F Q+2(\delta F)^2\delta Z\rangle_t>0 .
$$

All centering is under the tilted measure. This is a local stationarity statement. It does not guarantee a unique or global solution. [Solver](stationary.py) · [old and new banks](data/response.json).

For a change of density multiply the Hamiltonian by $(r'/r)^2$ before taking a derivative at $r'=r$. The kinetic prefactor is then constant, and the explicit derivative of the potential is $V=10^6 V_{\rm scaled}/(Nr^2)$. Set $P=\partial_r\log|\psi_{\rm parent}|$ and $R=K\nabla F\cdot\nabla P$. The transfer family holds the scaled backflow and nodes fixed. The derivative of the stationarity equation gives

$$
\boxed{
\frac{dt_*}{dr}=-\frac{\operatorname{cov}_t(F,V)+
\langle R+2tR\delta F+2tQ\delta P+2\delta Z\,\delta F\,\delta P\rangle_t}{M}
}
$$

To derive it, use the exponent $tF+dr\,P$ on the reference wavefunction. The kinetic integrand changes by $2t\,dr\,R$, the density derivative supplies $2\delta P$, and differentiation in $t$ produces the expression above. Moving nodes require additional terms. For this bare family the log is affine in $\sqrt r$ and $r$, so a symmetric difference in $\sqrt r$ gives its derivative exactly in exact arithmetic.

On 26/30 the Coulomb, spin-path and charge-path contributions to the slope are **+.07123 − .20274 − .03547 = −.16697 ± .00737**. A separate finite difference of the reweighted stationary roots gives −.15782 ± .00665, correlated with the first estimate. Their paired discrepancy is .00915 ± .00652. [Implementation](implicit.py) · [Source data and uncertainty](data/implicit.json).

### A forecast with no target fitting

The spin-path term falls from −.203 at 30 to −.125 at 90, close to inverse square-root scaling. The full slope changes too. Keeping $dt_*/d\sqrt r$ constant is an approximation informed by the exploratory sweep. It is exact only to first order at the source. From the 26/30 coefficient and derivative alone,

$$
\boxed{\hat t(r)=-1.785673-2\sqrt{30}\,(0.1669733)(\sqrt r-\sqrt{30}) .}
$$

We chose this functional form after examining other sizes and then froze it for [four fresh tests](predict.py). Predictions share the source uncertainty. The measured optima use new target samples centered on each predicted state. The final column is the estimated energy saved by refitting, including the positive bias from optimizing on the same target sample.

| Target | Source forecast | Measured optimum | Estimated remaining µHa/e |
|---|---:|---:|---:|
| [58/75](data/predict58_75.json) | −7.608 ± .267 | −7.329 ± .156 | .025 ± .029 |
| [90/37](data/predict90_37.json) | −2.893 ± .110 | −2.498 ± .092 | .186 ± .091 |
| [114/50](data/predict114_50.json) | −4.701 ± .157 | −4.443 ± .112 | .050 ± .044 |
| [98/110](data/predict98_110.json) | −10.951 ± .407 | −11.027 ± .230 | .001 ± .006 |

The 90/37 miss is about 2.75 combined SE. The estimated penalty there is about two sampling SE before accounting for selection. No target root used less than .987 weight ESS. The earlier linear rule is competitive near 37–50. On 98/110 the new rule beats the linear one by .966 ± .186 µHa/e in a paired estimate, ESS .678. The extreme-density walks test this mathematical family only. They do not identify the physical phase.

Gemini's proposed $6(\sqrt{20/r}-1)$ is a fractional rescaling applied to an additive coefficient. In this implementation both spin components already contain $\sqrt r$ and $r$ terms, and the direction is fixed in absolute log units. Also, gains and optimal coefficients have different units and depend on the curvature. In independent direct simulations the old linear rule beat the bounded proposal by 5.42 ± 1.44, 6.54 ± 1.35 and 7.61 ± .65 µHa/e at [74/50](data/far74_50.json), [60](data/far74_60.json) and [90](data/far74_90.json). It also won at [26/60](data/far26_60.json) and [90](data/far26_90.json). Compare direct means at 90, where endpoint reweighting is poor. This tests the stated coefficient 6. It does not exclude other saturating fits.

## What remains of the intermediate-phase signal?

For the eight 74/30 states the mean exchange-adjusted straight-pair excess is **+.766 ± .111 percentage points**. All eight point estimates are positive. This is a descriptive equal-weight average over related trial functions with independent walk seeds. The uncertainty excludes systematic trial bias. The [control](../shells/exterior.py) conditions on the full exterior and compares two versus four matching neighbors under the free Slater relabeling law.

On nonoverlapping neighbor disks the sixfold correlation averaged over all disjoint distances is $(5.83\pm1.97)10^{-5}$. At separations beyond 6.6 it falls to $(0.48\pm2.25)10^{-5}$. The corresponding distant exchange-adjusted spin-axis correlation is $(-6.33\pm3.47)10^{-5}$. The bins are exploratory. The residual and distant-axis statistics measure different properties. [All eight walks and higher densities](data/order.json).

Across the six densities 20, 25, 30, 34, 37, 40, reweighting by the new correction shifts the mean residual by +.057 ± .044 pp at 74 and +.102 ± .051 pp at 114. [By cell](data/local.json) · [Averages](data/summary.json). The local signal survives this particular energy improvement. Its existence alone does not establish long-distance nematic or hexatic order. The earlier [sensitivity experiment](../shells/README.md) still shows that other inexpensive changes can move it. Neither a symmetry-breaking transition nor a thermodynamic decay exponent follows.

## What transfers to the 54-electron cube?

The cube fills all $27$ orbitals per spin with Cartesian momentum components in $\{-1,0,1\}$ and accommodates a $3^3$ array of conventional BCC cells. The HF check gives $1.06342000007/r^2-0.49417527067/r$ Ha/e. The potential coefficient includes −.23283455 self and −.26134072 exchange. [Finite-cell calculation](summary.py).

### Amplitudes and the density path

[Six damped kinetic metric updates](fluid.py) adjust 13 charge shells, 13 spin shells and four cusp-free radial terms in each channel. The control is the weak [14 to 54 transfer](../stiffness/cube.py) with the small cell's radial cutoff. All values here are direct VMC µHa/e, with positive gains indicating a lower energy.

| $r_s$ | Control | New amplitude stage | Gain |
|---|---:|---:|---:|
| [30](data/fluid54_30.json) | −22476.09 ± 4.98 | −22656.00 ± 3.90 | 179.91 ± 6.32 |
| [60](data/midpoint.json) | −12009.81 ± 2.32 | −12212.52 ± 1.62 | 202.71 ± 2.82 |
| [90](data/fluid54_90.json) | −8146.52 ± 2.77 | −8425.47 ± .67 | 278.95 ± 2.85 |

At 60 we [interpolated](midpoint.py) the complete dimensionless parameters of the two amplitude-stage endpoints linearly in $\sqrt r$ before reconstructing the cusp. There was no training at 60. The split in time for the interpolated state was −2.37 SE, so repeat it before precision comparisons. The large gains combine multiple changes and use a weak baseline.

For scaled separation $x$, the same- and opposite-spin Coulomb cusp slopes are $r/(d+1)$ and $r/(d-1)$. Half their difference has slope $-r/(d^2-1)$. To remove the cusp from a spin density derivative, add $x(1-x/c)_+^{10}/(d^2-1)$ inside the spin radial function. The exponent 10 is a basis choice. In 3D the prefactor is $1/8$. At 54/60 the remaining stationary coefficient in these derivative units is −9.06 ± 4.03. The held-out gain is only .227 ± .215 with weight ESS fraction .990. The stationarity equation generalizes. The numeric 2D coefficient has no reason to do so.

### Alternating amplitude and backflow

The [nodal step](nodal.py) varies parallel and antiparallel radial backflow scales and the charge and spin displacements at the fundamental reciprocal vectors. Central differences retain determinant signs. The four tangents and parent enter a regularized generalized eigenproblem. This changes the nodes without demonstrating a change in their topology.

At [54/30](data/nodes54_30.json), the first backflow gain is 1.41 ± 1.10 on held-out chains and .31 ± .56 measured from the other endpoint. The next amplitude refit gives 7.04 ± 2.00 and a separate reverse check gives 5.02 ± .95. The [second nodal step](data/again54_30.json) is inconclusive at .06 ± .37 on the held-out chains. Prefer the post-refit state as a starting point.

At [54/90](data/nodes54_90.json) the first backflow step gives 3.97 ± .30 and 4.16 ± .15 from opposite directions. Its direct energy is −8429.31 ± .49. The next amplitude step looks favorable on a paired estimate (1.34 ± .44) but direct runs leave that individual gain uncertain.

One [post-refit run](data/again54_90.json) contained 24 consecutive identical observations and a second-step estimate of 100.88 ± 89.95 at ESS fraction .012. Discard that estimate. To check the frozen parameter vector we mixed in symmetric one-electron moves with probability .10 in production. The [first repeat](data/confirm.json) gave 4.50 ± .32 and 4.62 ± .28 paired but only 2.10 ± .73 direct with a 2.87 SE start-group difference in the new state.

The [longer repeat](data/restart.json) used 24 chains per endpoint, 4,200 warmup steps and 1,152 retained samples at stride 7. Half started at jittered Néel BCC positions, half uniformly. The longest repeat fell to three. The second backflow step took the energy from **−8428.92 ± .38 to −8433.46 ± .47**. The **4.54 ± .60** direct gain agrees with 4.47 ± .25 and 4.62 ± .25 paired, with weight ESS fractions .811 and .798. These three estimates share data. Use the direct result as the main one. The variation between repeats cautions against claiming sub-µHa/e certainty from a single short run.

[Structure factors](data/peaks.json) at 90 show $S_c(3,3,0)=1.2515\pm.0059$ and $S_s(3,0,0)=1.250\pm.012$ after the second update, averaged over equivalent directions. The correlated harmonic Néel reference gives 11.689 and 24.731. The charge values agree across starts. The spin values, 1.224 ± .017 versus 1.275 ± .014, still differ by about 2.3 SE. This fluid family does not develop the reference peaks. A crystal energy or phase boundary requires a separately optimized fermionic competitor.

[Portable evaluator](state54.py) takes a single scaled configuration with spin blocks of 27 each. [Checks](data/verify54.json) against the native evaluator include signs and log amplitudes on 12 points per stage, exchange and other symmetries, and finite differences on one point per stage. Maximum log discrepancy was below $1.5\times10^{-13}$ and gradient discrepancy below $10^{-8}$. The largest log Laplacian discrepancy converted to energy was .00051 µHa/e. These checks used NumPy. JAX and leaderboard verification remain separate.

```python
import numpy as np
from origins import state54
p = state54.weights(90, "second")  # or weights(30, "post")
sign, log_abs = state54.apply(np, x, p, 90)  # x is (54, 3), measured in rs
```

## Two quadrupoles have opposite signs on the same BCC crystal

In the [native features](../shells/moments.cpp), let $s_j=\sigma_i\sigma_j$ be the sign of neighbor $j$ relative to center $i$. For distinct ordered neighbors, with the common radial weights suppressed, the signed quadrupole uses $s_j s_k s_l P_2(c_{jk})$. The pair quadrupole uses $s_j s_k P_2(c_{jk})$. The latter matches the unsigned spectator in the proposed comparison, up to tensor normalization. Our normalized kernel is $P_2(c)=(dc^2-1)/(d-1)$ and $P_1(c)=c$.

On any balanced equal-weight shell with vanishing vector and traceless tensor sums, set $Z=2p-z$ for $p$ positive signs among $z$ neighbors. If exactly two are in the minority and their cosine is $c$, their signed vector or tensor sum has squared norm $F_m=8(1+P_m(c))$. Summing over the spectator gives

$$
D_{ms}=Z(F_m-z+2),\qquad
D_{m,\mathrm{pair}}=(z-2)(F_m-z),\qquad
D_{1d}=-(z-2)Z .
$$

The signed result follows by replacing the spectator sum by $Z-s_j-s_k$ and using the zero row sum of the full angular Gram matrix with unit diagonal. On BCC for $p=2$, signed $D_{2s}$ is −40 for the opposite minority pair and $+8/3$ otherwise. For $p=6$ these signs reverse. On a triangular ring with $p=2$ the values are −24 and 0. [Enumeration and full calculations](color.py).

For a perfect Néel first shell **every** $s_j=-1$. Thus $D_{2s}=+z(z-2)$ and $D_{2,\mathrm{pair}}=-z(z-2)$ per center, already opposite before adding any second neighbors. For a random balanced spin permutation at fixed positions the exact expectations are $3D_2/[(N-1)(N-3)]$ and $-D_2/(N-1)$ respectively. This uses sampling without replacement and the unsigned **quadrupole** of the same geometry. It is a coloring control, separate from fermionic exchange.

| 54 electrons, tight cutoff 2.4 | Signed | Balanced null | Pair | Balanced null |
|---|---:|---:|---:|---:|
| Ideal Néel with the cutoff tail | +1727.81 | −5.63 | −5068.67 | +95.64 |
| 2,048 correlated harmonic draws at 90 | +333.93 | −1.85 | −1258.48 | +31.53 |
| Refitted fluid amplitude at 90 | +3.91 | −1.43 | −65.07 | +24.31 |

[Window comparison](data/color.json) gives $(\beta,R^2)$ of (.08227,.767), (.07719,.783), (.04666,.458) for harmonic draws with cutoffs 2.4, 2.8 and the legacy wide window. On the fitted fluid the corresponding results are (.07603,.640), (.06719,.612) and (.04231,.425). Choosing the cutoff to maximize cancellation on a crystal can pick the wrong one for a fluid. Cancellation itself is not an energy criterion.

### Which quadrupole actually lowers energy?

[Matched comparisons](data/spectator.json) train on even chains and evaluate on odd chains, including a deliberate transfer from BCC starts to uniform starts in the 90 repeats. We used a single kinetic step inside an asinh log gate. On mixAAA the pair term alone gains 3.16 ± .42 µHa/e, versus −.038 ± .013 for the signed one. Its fitted sign reverses between mixAAA and mixBBB. Neither channel by itself gave a convincing gain on the post-refit 3D fluid at 30 or 90.

We then [tested redundancy](residual.py) on additional samples. For pair quadrupole $X$ let $a=\langle\nabla X\cdot\nabla F\rangle/\langle|\nabla F|^2\rangle$. Test both $X$ and $X-aF$ after adding the radial correction. The full kinetic cross term is retained. The first half trains the quadrupole coefficient and center, the second half scores it. Transferred states use the 26/30 forecast for the radial coefficient, B and star use a scalar refit on the first half.

| State | Pair alone | Pair after radial | Orthogonal pair after radial |
|---|---:|---:|---:|
| 74/30 transferred | 1.42 ± .43 | −.09 ± .18 | −.30 ± .16 |
| 114/30 transferred | 2.38 ± .69 | −.03 ± .03 | .01 ± .01 |
| 74/40 transferred | 2.64 ± .54 | .07 ± .27 | −.07 ± .17 |
| 114/40 transferred | 2.92 ± 1.81 | .01 ± .23 | −.004 ± .51 |
| 74/30 B | 2.05 ± 1.00 | .09 ± .20 | .20 ± .20 |
| 74/30 star | .46 ± .29 | .94 ± .48 | 1.03 ± .38 |

[Details](data/residual.json). Weight ESS on 114/40 is only about .34 after the radial change. The pair feature has kinetic correlation .43–.44 with the radial one. Its remaining norm is large but it carries little additional energy gradient on the transferred states. This is why feature orthogonality alone is insufficient for model selection.

### Frozen test on the optimized 74/30 state

Use the original [star74_30.npz](../shells/star74_30.npz) without an additional transfer step or a change to its gate. With the wide pair quadrupole $X$ measured at physical positions in $r_s$ units, the full new log amplitude increment is

$$
0.4215272623 F-\operatorname{asinh}\!\left[0.0006447405253
(X-450.1868874 F-128.7547637)\right].
$$

[Fresh repeat](data/repeatstar.json) with 24 chains × 1,024 retained configurations, 3,000 warmup steps and stride six gives **1.025 ± .241 µHa/e** for the combination, weight ESS fraction .976. The radial step alone gives .310 ± .279, the further increment .714 ± .418. The estimates are correlated and the further increment alone is inconclusive. This is a paired integration-by-parts estimate on fresh parent samples, with no direct sampling of the new state. It is a candidate for independent verification.

[Portable patch](star_patch.py) · [Fresh sampling](repeatstar.py) · [Native comparisons](data/checkstar.json). The patch uses index 10 in the portable shell vector, corresponding to index 11 in the native features. The maximum log discrepancy is $2.61\times10^{-11}$ or less on 16 configurations, with a finite-difference correction gradient discrepancy below $1.14\times10^{-10}$ on one. A compression check on 1,024 uniform inputs has no new positive log mass ratios. Both versions have three positives at .85 and none at .5 or .14. This check cannot establish global sampling safety.

```python
import numpy as np
from origins import star_patch
params = dict(np.load("shells/star74_30.npz"))
sign, log_abs = star_patch.make()(params, x_bohr)
```

## A computable crystal correction in both dimensions

A Gaussian mean of the full periodic interaction misses the wavefunction response to the cubic force. The leading anharmonic correction includes both first-order quartic and second-order cubic terms. This is a standard lattice perturbation approach, see [Carr, Coldwell-Horsfall and Fein (1961)](https://doi.org/10.1103/PhysRev.124.747) for earlier 3D work. Here the finite-cell calculations use the actual reciprocal grids and periodic Coulomb derivatives.

Let $u$ be displacements in units of $r=r_s$, $H$ the dimensionless potential Hessian, $\omega$ its positive square-root eigenvalues and $T$ the total dimensionless third derivative in normal coordinates. Remove translations. Write $\Gamma_R=\sqrt r\,\langle(u_i-u_j)(u_i-u_j)^T\rangle$ in the harmonic Gaussian, and $U^{(4)}(R)$ for the fourth derivative of the periodic pair potential. Then in Ha/e

$$
\frac{E}{N}=\frac{e_M}{r}+\frac{\sum_a\omega_a}{2Nr^{3/2}}
+\frac{\eta_4+\eta_3}{r^2}+\cdots,
$$

$$
\eta_4=\frac{1}{16}\sum_{R\ne0}U^{(4)}(R):(\Gamma_R\otimes\Gamma_R),\qquad
\eta_3=-\frac1{48N}\sum_{abc}
\frac{|T_{abc}|^2}{\omega_a\omega_b\omega_c(\omega_a+\omega_b+\omega_c)}.
$$

The quartic factor is $3/(2\cdot4!)$ by Wick contraction and pair counting. The one-phonon trace of the cubic force vanishes by inversion. For the three-phonon term, the six contractions, two cubic factorials and three factors of $1/2$ give $1/48$. Momentum conservation fixes the third wavevector. The [implementation](phonons.py) therefore needs only $O(N^2)$ momentum pairs at fixed dimension, with blocked storage. Small cases cross-check a full Cartesian contraction and a second Ewald splitting. At 54 the discrepancies are below $2\times10^{-15}$. The BCC54 zero-point coefficient is 1.30945348770.

| Lattice | $N$ | $\eta_4$ | $\eta_3$ | Total |
|---|---:|---:|---:|---:|
| 3D BCC | 54 | .25989418 | −.57005267 | **−.31015849** |
| 3D BCC | 1,024 | .19390669 | −.54439106 | **−.35048437** |
| 2D triangular | 64 | .20388221 | −.16199136 | **+.04189085** |
| 2D triangular | 1,024 | .20423034 | −.16296241 | **+.04126793** |

[All 15 finite cells](data/phonons.json). These are asymptotic coefficients for the labeled crystal. They exclude particle exchange and are not extrapolated to infinite size. In particular at 54/90 the truncated series gives −8459.41 µHa/e, which is not a variational bound. The positive Gaussian excess is not the full anharmonic correction. Even its own scaling has higher orders. The [Gaussian Fourier integral](gaussian.py) uses the harmonic characteristic function $\exp[-q^T\Gamma_R q/(2\sqrt r)]$. At 54/90 the Gaussian gives −8391.85 compared with harmonic −8421.12, an excess of 29.27 µHa/e.

### One filtered displacement instead of a three-mode denominator

For $\Omega=\omega_a+\omega_b+\omega_c$, approximate $1/\Omega$ by $f(\Omega)=(4/3)\exp(-.47\Omega)$. This rounded approximation was chosen after examining the spectrum. The exponential factorizes into three identical filters. If $V_3(y)=T[y,y,y]/6$ in a consistent coordinate basis, take

$$
v=-\frac43\sqrt r\,V_3\!\left(e^{-.47\sqrt H}u\right),\qquad
\Delta\log\Psi=\operatorname{asinh}(v).
$$

After precomputing the filter, a dense matrix-vector product and pair sum suffice. The gate keeps polynomial amplitude tails and the correct first-order response. With weights $w=|T_{abc}|^2/(\omega_a\omega_b\omega_c)$, the fraction of the leading cubic gain is

$$
\frac{\sum w(2f-\Omega f^2)}{\sum w/\Omega}
=1-\frac{\sum w\Omega(f-1/\Omega)^2}{\sum w/\Omega}.
$$

[Measured fractions](data/gaussian.json) are .99528 on BCC54, .99781 on triangular 64 and .99758 on triangular 144. These fractions concern only the leading perturbative cubic gain. They say nothing about the fraction of exact finite-density correlation energy recovered.

For a finite-density check we used 8,192 independent Gaussian draws per density with antithetic $+u,-u$ partners, common normals across densities, the periodic potential and an integration-by-parts kinetic difference. At unit scale the gate [improves](data/trial.json) the Gaussian by **35.41 ± 1.39 µHa/e at 90** and **21.45 ± .82 at 120**, with ESS fractions .211 and .221. The resulting energies are −8427.46 ± 1.23 and −6474.80 ± .73. The [trial](trial.py) uses unwrapped displacements of labeled particles. It has no electronic antisymmetrization or periodic sum over site assignments. Do not rank it against the fermionic fluid or use it to locate melting.

## Reproduction and next decisions

From the research folder run `python origins/check.py` to validate the stored summaries and portable weights using NumPy. For the simulations run `bash origins/replay.sh` in a disposable checkout with the earlier research dependencies including NumPy, SciPy, a C++17 compiler and OpenMP. It can launch the earlier suites and overwrite generated outputs. The stages were run individually. The entire cold dependency chain was not rerun end to end. Seeds are fixed in the scripts. Errors are sampling estimates conditional on the model and usually leave-one-chain jackknife estimates. Weight ESS is a fraction and excludes time correlation.

1. Use [transfer.py](transfer.py) only on its matched bare 2D parent. On a changed state measure the radial kinetic projection and one scalar stationary root first. Re-evaluate any extra angular term on held-out chains after that change.
2. For 3D start with [54/90 second](data/again54_90.json) and [54/30 post](data/nodes54_30.json). Validate both with independent signed local-energy implementations and repeat before a leaderboard comparison.
3. For melting, compare a periodic antisymmetric crystal carrying the cubic response with a separately optimized fluid in the same cell. Keep charge peaks, spin peaks and long-distance orientational measurements separate. The asymptotic crystal calculation and local spin contrast cannot substitute for that comparison.

