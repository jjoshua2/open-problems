# Removing local deformation and uniform translations from the flow determinant

[Energy experiments](WAVES.md) · [Algorithm](wave_block.py) · [Stress tests](volume_stress.json) · [Paired noise calculation](noise_results.json)

The flow moves N electrons in eight steps. A dense Jacobian costs quadratic storage and a dense determinant costs cubic work. We can factor the volume into local two-by-two matrices, a two-dimensional translation term and a nearly identity matrix accessible through products. On these three small systems a single independent real Gaussian per step gives a positive volume estimate with about 0.1% typical conditional relative noise. A second independent vector estimates the log-volume derivative. Sharing each pair across amplitude choices preserves much of the cancellation in the energy differences.

These are numerical experiments on saved inputs. All reported physics uses the original dense estimator. No end-to-end timing advantage has been established. The orbital determinants, sampling, other energy terms, solver iteration counts, overlap at larger N and accumulation of residual variance remain open.

## An exact identity for each step

Write $A=I+H/8$ for the symmetric positive definite Jacobian of one displacement step. The two normalized uniform translations are the columns of U obtained by stacking N identity blocks divided by $\sqrt N$. Then $AU=U$. Write $Q=UU^T$, $P=I-Q$ and choose

$$
D_i=I+\frac{N}{N-1}(A_{ii}-I)=\frac{N}{N-1}(A-Q)_{ii},\qquad
D=\operatorname{diag}(D_i)=LL^T,\quad S=U^TDU.
$$

Each block is positive for $N>1$ since a nonzero vector confined to one particle cannot be a translation. Define

$$
W=L^TU\,\operatorname{chol}(S)^{-T},\quad
B=L^{-1}(A-Q)L^{-T},\quad T=B+WW^T.
$$

W has orthonormal columns spanning the null space of B. Each diagonal block of B is $(1-1/N)I$, so $\operatorname{tr}T=2N$. The normalization also makes $T=I$ when $A=Q+P(I_N\otimes D_*)P$ for any common positive two-dimensional strain $D_*$. We obtain

$$
\boxed{\det A=\det T\;\frac{\prod_i\det D_i}{\det S}}.
$$

For a proof, expand $\det[L^{-1}(A-Q+\epsilon Q)L^{-T}]$. Before whitening this is $\epsilon^2\det A$, with whitening dividing it by $\det D$. In a basis ending with W, the first nonzero coefficient is the product of the nonzero eigenvalues of B times $\det(W^TL^{-1}U)^2=\det(S)^{-1}$. Those nonzero eigenvalues multiply to $\det T$. Equating coefficients proves the identity. In code the action of $A-Q$ is $PAP$.

## Positive estimator and its variance

Put $C=T\exp(I-T)$. The trace identity gives $\det C=\det T$. Its eigenvalues $c=t\exp(1-t)$ lie in $(0,1]$. With $z\sim\mathcal N(0,I)$ use

$$
R=\exp[(\|z\|^2-\|C^{-1}z\|^2)/2].
$$

A Gaussian change of variables gives $\mathbb E R=\det T$. In exact arithmetic $0<R\le1$. Direct integration yields

$$
\log\frac{\mathbb E R^2}{(\mathbb E R)^2}
=-\frac12\sum_j\log\left[1-(1-c_j^2)^2\right].
$$

This starts at fourth order in $t-1$. Products of independent steps add the log second-moment ratios. The plain Gaussian uses $C=A$, which can have infinite variance when an eigenvalue reaches $\sqrt2$. The earlier trace-only control uses $C=A\exp(I-A)$ and restores $\exp(\operatorname{tr}(A-I))$. Large compressions still leave it noisy.

For $Y$ the directional derivative of A along the propagated input score, $YU=0$. With an independent projected Gaussian $w=P\xi$ the estimator

$$
\operatorname{tr}(D^{-1}Y)+w^T(A^{-1}-D^{-1})Yw
$$

has mean $\operatorname{tr}(A^{-1}Y)$ by cyclicity. Its variance is $2\|\operatorname{sym}[P(A^{-1}-D^{-1})YP]\|_F^2$. The first term requires only local blocks. Independent weight and slope probes preserve the conditional expectation of their product. The self-normalized energy is still a ratio. Matrix-free code uses complex-step differentiation, Taylor action and conjugate gradients. All unbiasedness statements assume exact arithmetic and exact operators.

## Numerical evidence

[stress_volume.py](stress_volume.py) integrates the probe variance by dense eigensystems on four fixed times from every chain, plus 15 scale factors applied to four backgrounds, with and without splitting the cloud. That is 648 tests. Entries are conditional relative standard deviations as fractions for the entire eight-step product. The last two columns are maxima over 60 compressed clouds and 60 split clouds respectively.

| Cell | Median plain | Median trace only | Median local blocks | Compressed worst, trace → blocks | Split worst, trace → blocks |
|---|---:|---:|---:|---:|---:|
| 45, 22 | .384 | .00280 | .00111 | 11.99 → .0532 | .599 → .0899 |
| 50, 22 | .405 | .00296 | .00117 | 69.75 → .0644 | .820 → .1127 |
| 37, 10 | .345 | .00254 | .00105 | 2.31 → .0369 | .348 → .0590 |

The split-cloud cases remain a warning. One volume estimator can be noisy even for a well-defined invertible flow. [Matrix-free vs dense](block_results.json) using identical probes on two regular points and one compressed point per cell agreed to within $2\times10^{-10}$ in per-step log weight and directional log derivative. On the first point of each of the 24 chains, replacing both terms with shared probes changed the H/3 vs profile contrast by −.0151, −.0157 and +.0256 µHa/e respectively. [Single-seed numerical check](pairing_results.json). These subsets do not constitute new energy estimates.

## Conditional bounds including the random denominators

[wave_noise.py](wave_noise.py) integrates out the probes on all 5,760 archived configurations. Condition on the saved draws. Let $p_{ai}$ be exact normalized weights of arm a, $e_{ai}$ the stored energy contributions and $h_{ai}=p_{ai}(e_{ai}-\bar e_a)$. Let the volume multiplier divided by its exact value be $R_i$ with mean 1 and variance $c_i$. Let $d_i$ be the independent zero-mean slope error in energy units with variance $v_i$. Draw independently across configurations and share probes between arms with identical flow and input score. The energy perturbation is exactly $X_a/(1+Y_a)$ with

$$
X_a=\sum_i[h_{ai}(R_i-1)+p_{ai}R_i d_i],\qquad
Y_a=\sum_i p_{ai}(R_i-1).
$$

Thus $\sigma^2(Y_a)=\sum p_{ai}^2c_i$ and

$$
\sigma^2(X_1-X_2)=
\sum_i \left[(h_{1i}-h_{2i})^2 c_i+(p_{1i}-p_{2i})^2(1+c_i)v_i\right]
$$

where the sum covers both terms. Set the other arm to zero for each separate variance. With $t=\sqrt{5/.01}$, Chebyshev and a union bound on $X_1,X_2,Y_1,Y_2,X_1-X_2$ give a **per-cell 99%** absolute perturbation bound

$$
t\sigma(X_1-X_2)+
\sum_a\frac{t^2\sigma(X_a)\sigma(Y_a)}{1-t\sigma(Y_a)}
$$

when the denominators are positive, as checked. This handles random normalization without assuming Gaussian energy errors. The middle two columns below concern the centered numerator difference. The bound concerns the actual ratio difference.

| Cell | Independent SD | Shared SD | 99% bound | Sampling SE |
|---|---:|---:|---:|---:|
| 45, 22 | .01847 | .00223 | .05044 | 2.086 |
| 50, 22 | .01682 | .00128 | .02916 | .951 |
| 37, 10 | .05578 | .00333 | .07570 | 2.771 |

All values are µHa/e. Bounds rounded up. They cover only the extra probe randomness under exact linear algebra, conditional on these configurations. They exclude mesh and solve error, ordinary sampling error and wavefunction bias. They do not authorize relaxing any chain or compression check.

## Products without forming the Jacobian

[wave_mesh.py](wave_mesh.py) spreads each particle to a Gaussian window of width .5 in spacing units on a periodic square of side $\sqrt{\pi N}$. The mesh spacing is at most .16. Correct the two windows by $\exp(q^2 w^2/2)$ in the Fourier multiplier and remove the self term. The full profile and fractional gradient agree with direct sums to within $3\times10^{-13}$ and $10^{-12}$ on 144 comparisons including translations and contractions. Coarser grids and their errors are [archived](mesh_results.json).

For a separate free-space check use $\operatorname{erfc}(cq)/q=(2/\sqrt\pi)\int_c^\infty e^{-u^2q^2}du$. Substitution $2u=\tan\theta$, $b=\cos^2\theta$ gives the pair kernel for $y=|r_{ij}/r|^2$

$$
-\frac{2p\tau}{r\sqrt\pi}\int_{\arctan(2c)}^{\pi/2}
e^{-by}\left[bL_1(by)-\delta\frac23 b^2 L_2(by)\right]d\theta .
$$

Here δ selects the flat profile and L denotes ordinary Laguerre polynomials. Independent Hankel quadrature checks this formula. Single-image truncation would discard the long tail.

[wave_flow.py](wave_flow.py) uses width .32, spacing at most .12 and a six-width cutoff. The displacement is the fractional gradient of $\frac12\sum_q C_q|\rho_q|^2$ over both signs with $C_q=\sum_i \pi s_i e^{-q^2/(4a_i)}/(312 a_i^2 N\,\pi N)$ from the [six inherited velocities](MODES.md). Differentiate spread and gather to get Hessian products. Separable Gaussian multipliers give the same-particle blocks through one-dimensional stencil autocorrelations. Solve for the inverse transpose at each step and invert positions by fixed point on the tested cells. [Dense checks](flow_results.json) give errors below $2\times10^{-15}$ for displacement, $2\times10^{-13}$ for a Jacobian increment product, $8\times10^{-13}$ for recovery and $10^{-10}$ for transported gradients.

At fixed resolution and fixed stencil size each product costs $O(N\log N)$ and linear storage. Iteration counts and the necessary number of probes may grow. A small conditional variance at N up to 50 does not prove a uniform bound. A useful next scaling diagnostic is the sum of fourth powers of the residual eigenvalue shifts per particle.

The ingredients have precedents in [spectral Ewald gridding](https://arxiv.org/abs/1712.04732), [Gaussian determinant reweighting](https://arxiv.org/abs/1306.3962) and [lattice determinant filtering](https://arxiv.org/abs/1805.03560). The specific local normalization, translation completion, paired variance bound and tests here concern the electron displacement map. No priority claim is made.
