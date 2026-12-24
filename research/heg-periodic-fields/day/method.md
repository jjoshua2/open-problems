# Independent energy and triangular density fields

## 54 electrons

[Oracle](oracle.py) reads the two parameter files and uses the [same wavefunction definition](../follow/method.md). Production paths do not load the native determinant, gradient, density, projection, Ewald or Markov kernels. It expands orbit representatives by signed permutations, constructs the actual spin-rotated determinants using 18 polar nodes and differentiates the signed sum in CPU PyTorch float64. Ewald uses a different split, $3.35/L$. [Checks](data/oracleChecks.json) compare gradients and potentials on 16 held configurations and full autograd kinetic traces at both signs. This tests agreement for the specified state. Parameter provenance and Hamiltonian convention are shared.

[Chains](chain3.py) use Philox seeds, two Langevin scales with a smooth saturating proposal drift, random up/down swaps, independent global recoloring and two initial widths. The alternative primitive integration basis is $L/3$ times $(1,0,0),(0,1,0),(1/2,1/2,1/2)$. The endpoint/midpoint proposal uses .12/.76/.12 probabilities and a wrapped Gaussian of width .136 with 1.5% uniform mass. Its image sum uses ±3. With signed product weight w over the mixture density, periodic integration by parts gives

$$
E=\frac{\sum w(V+K g_-\cdot g_+)}{\sum w},\qquad
g_\pm=\nabla\log|\Psi(X\pm u/2)|,\quad K=5\cdot10^5/(Nr_s^2).
$$

Positions are scaled by $r_s$, energy in µHa per electron, $V=10^6 V_{\rm Ewald}/(Nr_s)$. For any smooth periodic vector field F the same weighted integral of
$K[\nabla\cdot F+(g_-+g_+)\cdot F]$ vanishes by integrating the divergence of the **signed product** times F. [Variance reduction](report3.py) subtracts a linear combination of these zero integrals, fitted only on adapt by regularized least squares on the signed ratio influence. Features are radial pair displacements with Gaussian bumps times a compact taper and the gradients of low density stars. Neither this estimator nor the raw gradient estimate uses the local Laplacian. Report both and the fitted combination itself. The latter is a check on equilibrium.

## Faster exact spin sampling

At $t_0=1/2$ define $M_0=[A,SB]$ with $S_{ii}=\pm1/2$ for down/up. Write $W=M_0^{-1}$ and $C=WB$ partitioned into A and B rows. Then $M=M_0-\delta B[0,I]$ for $\delta=t-t_0$. The determinant lemma gives $\det M=\det M_0\det(I-\delta C_B)$. Put $R=(I-\delta C_B)^{-1}$. Let H and U be the signed quadrature averages of R and $\delta R$ respectively. Differentiating with respect to the original orbital entries, the needed inverse matrices are

$$
W_A+C_A U W_B,\qquad H W_B S-U W_B.
$$

This follows from Woodbury and $I+\delta C_B R=R$. [Sampling](reduce.h) does one full inversion and solves half-size pencils for drift. A bad pivot or cancellation falls back to the original integrator. Local energies still use full quadrature. [Checks](data/planeChecks.json) cover direct comparison, the twist signs and the primitive translation cell. Only the collinear case is covered.

## Equilibrium

[HMC](sample2.py) uses unit Gaussian momenta, force twice the log-amplitude gradient, a reversible leapfrog trajectory and an exact Metropolis correction. Spins use the assignment proposal from the [previous round](../follow/method.md). In addition to the raw kinetic residual for pinned log amplitude $\ell$, $g=\nabla\ell$, define $H=(1+|g|^2/(5N))^{-1}$ and $e=g/|g|$. The pinned expectation of

$$
-KH[\Delta\ell+2|g|^2-2(1-H)e^T(\nabla^2\ell)e]
$$

is zero by integrating $\nabla\cdot(|\Psi|^2 H g)$. The multiplier suppresses the nodal pole. Use a central directional difference of gradients at step .00002 and a half-step check. Keep this diagnostic separate from the signed translation kinetic balance and from the variational energy. The step-size test changes .124 × 5 to .088 × 7 with almost fixed trajectory length.

## From 64 to 128

Use the first reciprocal lattice star $\{G\}$, one of each inversion pair. Include all allowed $0<|q|\le1.3 |G|$. [Density correction](densities.py) sums

$$
\frac{a(q)}{N |q|^{3/2}}|\rho_q|^2,\qquad
\frac{b(k,G)}{N^2}\mathrm{Re}\,(\rho_k\rho_{-k-G}\rho_G).
$$

The first sum uses a half-plane. The second uses unordered pairs of nonzero legs with a designated G and weight 1/2 for coincident legs. Pair coefficients live on the triangular symmetry wedge, with radial and angular dependence. For the cubic sums fold $(k+G/2)/|G|$ into absolute parallel and transverse coordinates by reflection and interchange. Use the exact grid knots at 64, interpolate coefficients linearly on their Delaunay triangulation, and extend by nearest value beyond the hull. The same rule applies at both final twists. The 128-specific fit labels a different experiment. The [C++ product rule](fourier.cpp) and [derivative checks](data/densityChecks.json) cover both cells. Ridge fits and the scalar signed reweighting identity follow the [previous derivation](../follow/method.md). Finite-step estimates are conditional on the fitted parameters.

### Failure of a large initial force

The polarized control at 128 and twist 11 had [an immobile chain](data/ferro11.json) despite 72.6% overall acceptance. Chain 12 never left its exact start. [Replaying 128 fresh proposals](data/stuck.json) from that point gave a maximum absolute log gradient of 79.1. The mean acceptance probability was $2.67\times10^{-24}$. The entire bank and the early score on it are invalid and retained only for diagnosis. The check on per-chain motion rejected the bank before fitting any polarized 11 parameters.

For subsequent HMC runs each half kick uses $\operatorname{clip}(\epsilon g,-1.5,1.5)$ componentwise. At the interior steps the same two half kicks combine. Each update is a volume-preserving shear, and the symmetric composition with a momentum flip remains an involution. The Metropolis test still uses the original target and exact momentum energy. The same proposal draws at the frozen point gave .921 mean acceptance with reversal error $1.91\times10^{-13}$. All recorded positions must be inspected for motion. A passed motion test is a necessary diagnostic, insufficient by itself to certify equilibration.

The first run writer reused the key chains for both the array and the chain count. [Recovery](recover.py) reconstructed individual ratios from the raw arrays for those jobs. Subsequent output distinguishes chains and chainCount. The original overall estimates and jackknife uncertainties were calculated before that output collision.

## Finite steps and movement of nodes

Let $\psi$ denote a real pinned spin component and $\psi_\pm$ its translates. Write $D=\psi_-\psi_+$ and $e=V-K[(\Delta\psi_-/\psi_-)+(\Delta\psi_+/\psi_+)]/2$. For a common translationally invariant scalar increment $u$, integration by parts gives the exact ratio

$$
 E[u]=\frac{\int D e^{2u}(e+K|\nabla u|^2)}{\int D e^{2u}}.
$$

The terms $-K\Delta u-K\nabla u\cdot\nabla\log|D|$ combine to give $2K|\nabla u|^2$ after integration by parts, canceling one negative square. This identity assumes the same amplitude change at the two endpoints. The [implementation](fit2.py) uses the signed translation weights for both ratios and a joint chain jackknife for the difference. Nodal differences invalidate this scalar estimator. Tail size, scalar ESS and signed ESS diagnose overlap, conditional on visited configurations.

For training on the pinned distribution, put $O_i=\partial_i\log|\psi|$, $b_i=\operatorname{Cov}(O_i,E_L)$ and $G_{ij}=K\langle\nabla O_i\cdot\nabla O_j\rangle$. The objective $2b^T v+v^T Gv$ is a surrogate. It omits the curvature of the reweighted energy and the momentum projection. In particular, a node-moving tangent can have divergent Dirichlet norm at a simple zero. Neither the in-sample decrease nor the alternative tapered metric gives a variational bound. The [joint solve](joint2.py) uses the unmodified sample matrix with diagonal damping and a limit on the standard deviation of the log step. [OpenMP reduction](gram.cpp) computes the Gram matrix in batches, one independent symmetric rank update per sample using single-thread BLAS.

Let A and D be the damped diagonal blocks for amplitude and node parameters, B the off-diagonal block. First solve $z=-A^{-1}b_a$ and $Y=A^{-1}B$. Then $(D-B^TY)v_n=-b_n-B^Tz$ and $v_a=z-Yv_n$. The amplitude-only control uses z and the same damping and step limits. Common spin-independent backflow includes the original three radial fields and four even powers multiplied by the existing cubic cutoff. Both spin blocks take identical values. Finite differences of the entire score enter the solve. No spin-only energy identity is applied to these states.

For the [two-sided comparison](compare2.py) retain the two pinned samples as separate strata. Each generates the same law of shift and anchor. For state j write $d_j=.92\psi_{j,0}^2+.04(\psi_{j,-}^2+\psi_{j,+}^2)$ and $w_j=\psi_{j,-}\psi_{j,+}/(d_j\rho)$ for shift density $\rho$. In the equal-mass mixture solve $\langle b\rangle=1/2$ with $b=\operatorname{logistic}(\log d_B-\log d_A-c)$ for the log normalizer ratio c. Then use weights $(1-b) w_A$ and $b w_B$ on the union of the two supports. Evaluate both local energies directly, refit c on every chain deletion and preserve the two stratum masses. Overlap is $4\langle b(1-b)\rangle$. The [two-cell checks](validation.py) independently build the backflow and Euler-rotated determinants from orbital positions, sum Ewald at another splitting, test the native scalar-inclusive score by finite differences, permute rows in the full raising sum and search a same-spin exchange path for a noncoincident nodal crossing.

## Normalized winding on an improved spatial parent

Let $B=P_0\prod_i\chi(\theta_i)$ and $W=B^TB$. At every configuration with $W>0$, use $F B/\sqrt W$ for fully antisymmetric polarized spatial parent F. For a real spinor the cross term vanishes since $B/\sqrt W$ has unit norm. The extra kinetic density is

$$
K\left[\frac{\|\nabla B\|^2}{W}-\frac{1}{4}\|\nabla\log W\|^2\right]\ge0.
$$

Here translations add one common spin rotation, removed by projection. A second-cell-vector wrap rotates one real spinor by $2\pi$, reversing its sign. The [measurement](locked.py) evaluates this cost on a systematic subset of the signed spatial samples, retaining covariance with the full parent ratio by deleting the same chain from both. At 128 the equal-final-twist gap to the same two polarized estimates is exactly the mean of the two paired costs. At each individual final twist the matching polarized estimate comes from the opposite bank to the winding source. At 64 a separate polarized 11 source is required to reach final 10. This construction can improve over a weaker historical polarized benchmark even though its mean cost against its own pair of spatial parents is nonnegative. A projected two-block state has no such bound.

## An elastic correction without assigning particles to sites

Write $\rho_k=\sum_i e^{ikx_i}$. With G running over the six signed first-star vectors of length g define

$$
C_k=\frac1{6N}\sum_G \rho_{G+k}\rho_{-G},\qquad
D_k=\frac1{3Ng^2}\sum_G G\rho_{G+k}\rho_{-G}.
$$

These transform with the phase of $\rho_k$. For a perfect crystal displaced by $u_i$, away from reciprocal lattice vectors, write $u_k=\sum_j e^{ikR_j}u_j$. Linearization gives $C_k=i k\cdot u_k$ and $D_k=i u_k$, using $\sum G=0$ and $\sum GG^T=3g^2 I$. Thus the perpendicular component measures a shear invisible at first order in the ordinary charge. The [analytic test](data/elasticChecks.json) imposes a transverse cosine wave and checks all four fields at both sizes.

Use the four fields $\rho,C,D_L,D_T$ with longitudinal and transverse components along and normal to k. Form real quadratic products divided by N. Include all even products and fit radial weights at $|k|/g=1/8,2/8,3/8,4/8$, linearly interpolating within and holding the first value below. Use one of each inversion pair up to the inscribed Brillouin disk. For a stripe allow extra $\cos 2\theta$ coefficients on even products and $\sin 2\theta$ on products odd under transverse reflection, relative to the stripe axis. The [native code](elastic.cpp) uses the product rule, in particular
$\Delta(\rho_a\rho_b)=-(a^2+b^2)\rho_a\rho_b-2a\cdot b\,\rho_{a+b}$.
This ansatz contains quadratic, cubic and quartic density correlations with no dependence on a measured spin. The harmonic limit is an identity. Energetic usefulness requires a finite-step test.

The [64 fits](acoustic.py) are residual corrections on the density-only parents. The [same frozen incremental weights](sound.sh) are tested on 128-specific density parents. Gains for the full fields at 64, 128/10, 128/11 were .235 ± .025, .232 ± .036, .157 ± .027 for the projected stripe and .218 ± .023, .122 ± .034, .182 ± .019 for the polarized crystal. The transverse subset alone saved .106 ± .016, .099 ± .026, .031 ± .019 and .074 ± .015, .072 ± .024, .127 ± .012 in the same order. Each subset was separately fitted. Gains need not add. These are paired scalar estimates on independent samples. They do not measure the marginal benefit on a later optimized parent.

## Reoptimizing the density dependence

At a new density r leave the scaled spatial nodes fixed. Use the physical cusp, multiply the first 18 smooth pair coefficients and the density coefficients by $\sqrt{r/32}$, and leave the gated correlations fixed. Call this log increment u. The [residual fit](rsfit.py) optimizes nine additive pair changes and two strengths on the original quadratic and cubic density fields. This is a smaller subspace than the 32 optimization.

Write $a=32/r$, $K_r=5\times10^5/(Nr^2)$ and let angular brackets include the signed translation weights and $\exp(2u)$. At this reference state use

$$
 b_r=\operatorname{Cov}_r(F,a^2 T_{32}+a V_{32}+K_r|\nabla u|^2)
 + K_r\langle \nabla F\cdot\nabla u\rangle_r .
$$

This is half the exact scalar variational gradient in the fixed basis F, obtained by differentiating the common-amplitude ratio. To isolate the density response use $b_r-a^2 b_{32}$ on **the same samples**. At $u=0$ this difference becomes $a(1-a)\operatorname{Cov}(F,V_{32})$. Assuming the parent stationary in this subspace suppresses fitting noise but introduces a bias if it is still improving. The step is −.85 times the inverse of the target kinetic metric with .08 relative diagonal damping applied to this difference. The 128 metric and gradient average independent twists equally. Use 512 systematic draws per chain at 32 for each training run, including both twists at 128. The three residual solves at 30, 31 and 33 share their 32 data. The [sweep](sweep.sh) measures energies directly on new chains at each target. The reverse scalar ratio estimates the cost of going back to the original square-root rule, conditional on training. Density-specific optimization here does not refit nodes.

## Magnetic domains

The [alternative collinear patterns](domains.py) sort sites by phase on the lattice. The first half of a commensurate period P has one spin orientation and the second half the opposite. A common translation advancing by P/2 maps the two groups into one another. After singlet projection both this operation and a full period preserve the sign for the chosen cells. Check that statement with the actual signed state, two primitive generators and a group exchange for each twist. Test the raising sum after the complete backflow and amplitude.

To avoid wrongly folding a large spin cell onto the charge unit cell, [sample](sample2.py) one of P/2 cosets with known probability. Each coset uses the same wrapped translation law in the original charge primitive, shifted by its lattice representative. The central coset has .70 mass. Off-center cosets split the rest between a uniform law and a wrapped inverse quadratic in phase distance. Divide by the coset selection probability and the shift density. Conditional anchor probabilities are .04/.92/.04 at the origin and .47/.06/.47 away from it. Record signed norm and centered energy by coset. A small estimate from a rare event is not evidence of zero overlap.

## Homogeneous fluids

[Plane-wave kernels](gasbuild.py) use real sine and cosine pairs with opposite momenta. At each twist, occupy the minority subset of the majority modes, then apply common backflow and common scalar correlations. Raising a minority spin duplicates an occupied spin-orbital, hence this is the highest-weight state with $S=S_z=(N_\uparrow-N_\downarrow)/2$. The three cases use $N_\uparrow/N=1,3/4,1/2$. The [checks](gascheck.py) include free kinetic energy and independent determinant signs, full raising sums, kinetic finite differences, alternative Ewald, permutation, wrap and common translations. These orbitals have zero total momentum already. Sampling uses unit translation weights. Open shells use explicit inversion pairs and a fixed tie order. There is no averaging over degenerate open-shell occupations. These spin-pure controls use the singlet cusp unless fully polarized.

## A translation estimator for the larger domain cells

The first sampler used a displacement extending over the entire spin primitive. The [paired estimator](cosets.py) separates the within-cell displacement u from an offset g among the m = P/2 spin cosets. Draw a nonzero g uniformly. For each of 0 and g evaluate the left, center and right amplitudes at $X+a+i u/2$, $i=-1,0,1$. Let $D_a$ be the sum of squares weighted by .11, .78 and .11, and write $B_{ab}=\psi_{a,-}\psi_{b,+}$. With anchor density $D_0$ and shift proposal $\rho$, use

$$
 w=\frac{B_{00}+B_{gg}+(m-1)(B_{0g}+B_{g0})}{\rho(u)(D_0+D_g)}.
$$

For the Hamiltonian numerator multiply each B by the potential plus the mean local kinetic energy **at its own two endpoints**. In the expectation, the substitution $X\mapsto X+g,\ g\mapsto-g$ exchanges the two cosets leaving the ratio invariant. Hence the effective anchor density is $(D_0+D_g)/2$. Translation invariance of the measure and averaging over g now produce exactly the sum over all relative offsets. This avoids anchoring midway between displaced spin patterns. It works for signed amplitudes. The raw arrays contain weights and weighted numerators so a small diagonal plus off-diagonal sum is never used as a pointwise divisor. The [phase analysis](orders.py) uses the paired weights. The same spatial samples underlie both estimates.

## Checking the kinetic residual

For pinned score g each partial log amplitude $f_j$ supplies a separate expectation-zero identity $-K(\Delta f_j+2g\cdot\nabla f_j)$. For the determinant contribution use the remainder after all smooth or cusp-bearing scalar terms. Their sum equals the raw pinned balance sample by sample. [Diagnostics](diagnose.py) omit successive blocks in the scalar evaluator and reconstruct these terms, including the entire nonlinear dependence within each gate. The code also estimates autocorrelation and batch errors and checks every coordinate of the log gradient plus the full gradient trace at the first point and the extrema of both balances. These identities probe sampling and derivative consistency. They do not authorize a posteriori shifts of the energy.

The [broader shift test](wide.py) uses an independent displacement mixture with widths 1.18 and 2.36 times the original width and probabilities .84, .13 and .03 for the two wrapped Gaussians and uniform component. Its left, center, right anchor masses are .15, .70, .15. The new estimates on each job share all physical coordinates with the old estimates. Quote the paired change separately and count the job only once in absolute energies.

## Matched score checks and sampling uncertainty

[Matched flux](matchflux.py) uses the pinned measures of two fits or twists. With fraction $g$ of the draws from B and $f=1-g$, solve for the offset c in $p=\mathrm{logistic}(2\log |B/A|-c)$ so that $\bar p=g$. The offset absorbs the unequal stratum mass. The A and B expectations are $a=\overline{(1-p)u}/f$ and $b=\overline{pv}/g$. Put $w=p(1-p)$ and $h=(p-g)/\bar w$. Linearizing both ratios and the offset equation gives influences

$$
 I_a=((1-p)(u-a)+h\overline{w(u-a)})/f,
 \qquad I_b=(p(v-b)-h\overline{w(v-b)})/g.
$$

Take differences before computing chain and batch errors, keeping job fractions fixed. Each comparison is a separate solve. Overlap is $\bar w/(fg)$. The pinned pair flux uses the full pair log factor, including its cusp. It has no reason to track the absolute projected energy. [Reevaluation](bankcheck.py) separately samples one point from every chain and checks its pinned local energy and pinned balance against the currently stored fit.

The alternative HMC schedule uses PCG64DXSM and draws a step independently in each chain at every refresh. It is uniform about the specified step with the specified relative half-width. That step is fixed over the entire trajectory. Every kick and drift has unit Jacobian even for a clipped force, and velocity reversal inverts the trajectory. With a full Metropolis test every component preserves the desired distribution. The initial round-trip test exercises the vector of step sizes. The default schedule retains Philox and a fixed step. The new repeat changes multiple aspects together, so cannot identify a cause of a bad split.

## Testing the density scaling assumption

Let $L(r)$ be the saving of the density response over the square-root amplitude law. Both parameter paths coincide at 32. The first-order contribution to $[L(33)-L(31)]/2$ is $-2b_{32}^T(\delta w_{33}-\delta w_{31})/2$, using the half gradient at the reference. An exact stationary point would remove this term. Odd curvature, shared training error and finite steps also matter. [report30.py](report30.py) compares the observed odd component with the in-sample linear prediction, making no independence claim. Its winding check uses the same final twist 10 for both sizes and rescales the measured 64 cost by the squared ratio of the physical spiral wavevectors. The norm adjustment, spin projection and changing spatial correlations can all change this coefficient.
