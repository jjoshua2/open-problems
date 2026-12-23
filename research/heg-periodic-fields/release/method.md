# Projected Slater estimator and close pairs

## Projection

Start in the balanced component of the collinear A-up, B-down determinant. In the Euler-angle average, left and right rotations about z both act with magnetic number zero. The remaining measure is $\sin\beta\,d\beta/2=dt$, $t=\sin^2(\beta/2)$. For $c=\cos(\beta/2)$ and $s=\sin(\beta/2)$, divide the up and down rows of the rotated determinant by $c,s$ respectively and multiply every B column by $cs$. The determinant is unchanged. Continuity extends the result to both endpoints.

$$
D(X)=\int_0^1\det\begin{pmatrix} A_u&-t B_u\\ A_d&(1-t)B_d\end{pmatrix}dt .
$$

Only m columns vary. Order $\lceil(m+1)/2\rceil$ Gauss–Legendre integrates this polynomial exactly before rounding. Use LU with partial row pivoting on the whole pencil, logarithmic scaling and signed sums. A bad pivot triggers a fresh rule of order one higher. A second failure stops the projected calculation. The inverse is only used on nonsingular pencils. No division by either orbital subblock. The rank-two row replacement test uses $\det(M+UV^T)=\det M\det(I+V^TM^{-1}U)$ at fixed spin-independent coordinates. Production recomputes the determinants. Regrouping to spin-major order multiplies a spin component by the parity of the regrouping permutation.

A body-center shift swaps A and B. A common spin rotation exchanges up and down with $(-1)^m$ from reversing one spinor. Reordering columns contributes $(-1)^{m^2}$, and the conventional shift of the B sites has even parity. Hence the projected sign is positive. The BCC primitive translation cell has half the conventional volume. The unprojected trial requires the conventional cell. For 2D the projected stripe admits both primitive triangular vectors, with signs verified for each twist. Only the old winding interchanges twists. At 108 a noncollinear parent has several input magnetic numbers. Average the right Euler phase first to extract the zero Fourier mode (at most m in absolute frequency), then do the polar integral on that component. A single collinear pencil omits these phase contractions.

## Kinetic and sampling equations

Use $X=x/r_s$, $K=5\times10^5/(Nr_s^2)$, and $V=10^6V_{\rm Ewald}(X)/(Nr_s)$ in µHa/e. With common log envelope U and projected spatial component D, the local energy is

$$
E_L=V-K\left(\Delta U+|\nabla U|^2+2\nabla U\cdot\nabla D/D+\Delta D/D\right).
$$

At each angular node let $F_{ia,j}=\sum_k(\partial_a M_{ik})(M^{-1})_{kj}$ in backflow coordinates, with Jacobian J and component Laplacian B. The determinant's first derivative ratio is $F_{ia,i}$. Its second derivative ratio is the orbital second derivative contracted with the inverse on the same row. On distinct rows it is $F_{ia,i}F_{jb,j}-F_{ia,j}F_{jb,i}$. Contract the second derivative ratio with $JJ^T$ and add $B\cdot F_{\rm diag}$. Sum each numerator weighted by the signed determinant before normalizing. A spin-only positive trace identity does not apply here.

Zero momentum uses idempotence of the translation projector. For symmetric endpoints $X_\pm=X\pm u/2$, integrate $\Psi_-\Psi_+$ times the mean endpoint local energy divided by the integral of $\Psi_-\Psi_+$. Sample one endpoint or midpoint from the pinned density with probabilities .04/.92/.04, undo that shift and divide the product by the entire three-density mixture and the shift proposal. As in the parent calculation, the wrapped Gaussian sum is truncated (here ±3 images) with a 3% uniform floor. Check kinetic balance against $K\nabla\log|\Psi_-|\cdot\nabla\log|\Psi_+|$. For two trials let $d_i$ denote each three-density mixture. Combine both independent banks in equal mass, solve $\langle b\rangle=1/2$ for $b=d_1/(z d_0+d_1)$ and multiply the two signed weights by $1-b,b$ respectively. Redo the solve on deleting each chain, adding independent stratum variances. This samples both supports.

Rank particles by a sublattice score. On the quotient by within-spin permutations the independent coloring proposal selects uniform k, then uniform exchanged subsets of size k. Its log Hastings correction is $2\log[\binom m{k'}/\binom m k]$. In the localized limit each amplitude is the signed beta integral $(-1)^k/[(m+1)\binom m k]$, up to row parity. Every proposal then accepts. With ambiguous rows frozen, let h active sites remain per color, u of the active particles be up, and b inactive B particles be up. Draw i up on active B with mass proportional to $\binom hi\binom h{u-i}/\binom m{b+i}^2$. Choose uniform subsets within both active groups. The Hastings correction is unchanged. [Proposal test](data/mix.json) on L10 raised average acceptance from .059 to .193 at h=48 but the squared change of $|k-m/2|$ was unresolved. The partial runs mix 75% partial and 25% global redraws on every fifth step, plus occasional random opposite-spin exchanges and joint Metropolis-adjusted Langevin moves. Starts alternate wider randomized and tighter ordered positions. At any width a singlet restricted to a score-defined subset has a rotationally invariant reduced spin density. Its magnetic-number histogram is a mixture of uniforms on $[-j,j]$, hence symmetric and increasing toward the middle. Uniformity across the full range is specific to maximal subset spin.

The pinned fit uses 12 chains, every third save, and holds out four chains for overlap and amplitude-only finite-step diagnostics. With log derivatives O, solve the quadratic with $b=\mathrm{cov}(E_L,O)$, $G=K\langle\nabla O\nabla O^T\rangle$, relative diagonal ridge .04 and the amplitude Schur complement. Limit the step to .82 and predicted log standard deviation .32. The kinetic metric on a nodal derivative can diverge at a moving zero. It serves only as a finite-sample regularizer. Chain halves, ridge .15 and direct fresh tests matter. The 3D map adds $(X_i-X_j)(p_{95}+p_{96}t)(1-t/9)_+^3$ for $t=r_{ij}^2$. Optional $p_{97}$ adds a same-site Gaussian of .55 times the precision and $p_{98}/\sqrt8$ mixes each of eight opposite sites. In 2D retain the existing mixed fields and adjust G and R. See [build](build.py) for inherited amplitude terms.

## A spin-pure cusp correction

Cancel the singular radial kinetic term at relative angular momentum l. The required scaled log slope after factoring out $r^l$ is $r_s/(d-1+2l)$. The common scalar gives $c_s=r_s/(d-1)$ to both leading channels. For an isolated pair the triplet requires $c_t=r_s/(d+1)$. [Bare finite differences](data/checks.json) confirm the excesses 22.5 and 21.3333.

On the full spin space the triplet projector is $(I+P_{ij})/2$ with spin exchange P. Overlapping projectors do not commute. [Eight-spin reference](channels.py) sums products over disjoint edge sets including the empty one. Each edge carries the triplet projector times $w_{ij}(\exp[(c_t-c_s)r f(r)]-1)$ with compact taper f. Excluding overlap alone fails because terms already covering i or j miss the correction. Suppress all edges touching a different coalescing pair to fourth order, with $w_{ij}=[1+r_{ij}^4\sum_{k\ne i,j}(r_{ik}^{-4}+r_{jk}^{-4})]^{-1}$. Then the remaining terms factorize through the desired order. [Checks](data/channels.json) give ungated triplet slopes 34.82 and 52.65 versus targets 10.667 and 22.5. Gating restores both. This reference enumerates matchings on a tiny open cluster.

The [native alternative](cusp.h) applies an equivariant spatial map to smooth backflow coordinates Y. Taper each inverse fourth power by $f(r)=(1-r^2/1.3^2)_+^3$ inside w. Use physical scaled separations to form the coefficient and the same image for Y.

$$
Y_i' = Y_i+\frac12\sum_{j\ne i}(Y_i-Y_j)w_{ij}(c_t-c_s)\frac{r_{ij} f(r_{ij})}{(1+8r_{ij})^2}.
$$

For an isolated approach $Y_i-Y_j=O(r)$ by equivariance. The pair difference gets the factor $1+(c_t-c_s)r+O(r^2)$, while terms from other neighbors of i or j vanish as $O(r^4)$. Spectator coordinates are even under the exchange. The leading odd determinant therefore receives precisely the missing radial slope and the leading even component keeps its slope. This argument assumes regular, nonvanishing leading coefficients away from multiple collisions and cutoff singularities. No spin labels enter the map. [BCC54](data/cusp54.json) and [triangle64](data/cusp64.json) pass derivative, raising and channel checks. The map is a different trial from the matching operator.
