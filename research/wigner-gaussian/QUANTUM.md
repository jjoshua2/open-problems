# Dilute quantum jellium on compatible and square tori

Research argument for review, 2027-01-01. [Classical comparison](RIGIDITY.md) · [Evidence and scope](README.md)

Take the two-dimensional continuum gas of area $N\pi r_s^2$ with the three-dimensional $1/r$ law on the plane, a uniform background, regular Ewald self term, periodic boundary conditions and Hartree kinetic energy $-\Delta/2$. We allow arbitrary fixed up/down populations. The trial assumes no extra restriction such as a prescribed total momentum. Put $\ell=\sqrt\pi r_s$, divide coordinates by $\ell$ and multiply energies by $\ell$. Write $e_0=\ell E_0/N$ and $w_A=w(A)$ at density one. In a normalized state,

$$
 \ell\langle H\rangle/N - w_A
 = \mathcal D+\frac{K}{2\ell},\qquad
 \mathcal D=\mathbb E[D(X)],\quad
 K=\frac1N\sum_i\|\nabla_i\Psi\|_2^2 ,
$$

where $X$ is a position sample, spin indices are summed, $D$ is the nonnegative per-particle classical excess of (2), and gradients are in scaled coordinates. The same estimates hold for mixed states by linearity of the expectations and Cauchy–Schwarz. Position diagonals have measure zero.

## Results and dependencies

For $r_s\ge625$ and all sufficiently large $N$,

$$
 \frac{c}{\sqrt{r_s}}\le e_0-w_A\le
 \frac{9}{\sqrt{r_s}}+\begin{cases}
 0 & \text{compatible triangular periods},\\
 C/\sqrt N & \text{square periods}.
 \end{cases} \tag{6}
$$

The lower bound requires shortest scaled period $>3a$ and uses the explicit atomic construction in [Section 5](RIGIDITY.md#5-quadratic-cost-near-the-first-shell). The compatible upper bound itself works for any index of the period sublattice. Constants $c,C>0$ are uniform in spin counts. We do not estimate $c$ numerically. In physical units this brackets the **order** of the correction above $w_A/(\sqrt\pi r_s)$ by $r_s^{-3/2}$ on compatible sequences, and for square boxes after taking thermodynamic liminf and limsup first. It does not identify a limiting coefficient or assume a thermodynamic limit exists.

For any state at most $\eta$ per particle above the scaled ground energy, averaging the [fixed-tolerance estimate](RIGIDITY.md) gives

$$
 \mathbb P(\text{uniformly tagged site fails the good test})
 \le \min\left(1,C_\epsilon(9/\sqrt{r_s}+\eta+C/\sqrt N)\right). \tag{7}
$$

Drop the $N$ term for compatible periods. **Only the sharp minorant statement, Sections 1–4 and the upper trial are needed for (7).** Thus every fixed tolerance succeeds with probability tending to one as $N,r_s\to\infty$ and $\eta\to0$ on these boxes. The fraction of bad sites also tends to zero in probability by Markov's inequality. Fixed nonshrinking periods can identify images, so use the lift unless the distinct-label guard in the classical proof holds. A common orientation over the whole sample, spontaneous symmetry breaking, a critical density and a finite-density phase assignment remain open here.

## 1. Compatible trial and the square-box construction

The [earlier localized trial](../five-physics-tests/wigner-peer/README.md#5-conditional-transfer-to-quantum-samples) works on a triangular lattice with one site per unit area. The following extension handles square boxes even for prime $N$.

In a square of side $\sqrt N$, choose $m=\lceil\sqrt N/a\rceil$ and $n=\lceil\sqrt N/(\sqrt3 a)\rceil$. The rectangle of sides $ma,\sqrt3na$ is a period cell of $A$ with $M=2mn$ sites and area $M=N+O(\sqrt N)\ge N$. Map that rectangle diagonally onto the square by $F$. Both singular values are $1+O(N^{-1/2})$. The full distorted array at density $M/N$ has electrostatic energy per point $w_A+O(N^{-1/2})$. Here are the details behind this shape step.

For a Bravais lattice of covolume $V$ with one point per cell, use the integral in (2) with background $\pi a^2/(Vt)$. It gives the same per-point energy on every supercell of the array, by the image sum and density. For $t\ge1$ the differentiated direct sum in a fixed neighborhood of identity is dominated by $C\sum_{p\ne0}t|p|^2e^{-c t|p|^2}$, plus $C/t$ for the differentiated background. For $t\le1$ the bracket after Poisson summation is $-1$ plus the sum over nonzero reciprocal vectors with prefactor $\pi a^2/(Vt)$ and exponential $\exp(-\pi^2a^2|F^{-T}k|^2/t)$ for undistorted dual vectors $k$. The derivative is bounded by a polynomial in $1/t$ times $e^{-c/t}$. Both estimates are integrable against $t^{-1/2}dt$, giving the asserted local Lipschitz continuity.

Keep a uniformly random subset of exactly $N$ sites. Let $h_0$ be half the regular self value in the square, of order $N^{-1/2}$ by scaling. For the same mean-zero kernel the off-diagonal part of the **per-particle** energy is multiplied in expectation by $(N-1)/(M-1)$, while $h_0$ is unchanged. This follows from the pair inclusion probability $N(N-1)/(M(M-1))$. Thus some subset has energy per particle at most $w_A+O(N^{-1/2})$. This exact-size step creates no net charge term: the Green function has zero mean for both particle numbers and the neutralizer follows the number retained.

For either set of sites use an orbital centered at each retained site,

$$
 f_h(x)=h^{-1}\sqrt{3/\pi}\,(1-|x/h|^2)_+,\qquad h=\tfrac12 r_s^{-1/4}\le.1 ,
$$

where $h$ denotes the orbital radius. Form the two Slater determinants with disjoint supports. The norm is one, the second position moment is $h^2/4$ and the Dirichlet integral is $6/h^2$. For symmetric position observables the displacements are independent up to relabeling. The scaled kinetic cost is $12/\sqrt{\pi r_s}$ per particle. A relative displacement has mean zero, second moment $\mathbb E|\xi|^2=h^2/2$, and length at most $2h$.

For large enough $N$ each singular value of $F$ is at least $.99$, so all nonzero undisturbed image distances exceed one. Along every displacement segment the distance stays at least $.8$ times the undisturbed length. The periodic Hessian away from poles is the absolutely converging sum of image Hessians, each bounded in operator norm by $2/|x|^3$. For instance differentiate the planar trace at height $z>0$, periodize the integrable Hessian with zero mean by boundary flux, and take $z\downarrow0$ by the summable tail, as in the linked trial. The sum of inverse cubes around any retained center is at most

$$
 \sum_{j\ge1}6j\left(.99 a\sqrt3 j/2\right)^{-3}<16,
$$

using the triangular shells $\max(|m|,|n|,|m+n|)=j$. Deletion only lowers this cap. Taylor's inequality with the pair factor gives excess at most $16h^2/(4\cdot.8^3)$ per particle. Adding the two costs gives the upper bound in (6). There is no assumption that the actual ground-state positions fluctuate independently.

## 2. A lower bound that keeps the exact classical reference

Fix $\epsilon_0$ as at the end of the classical argument. Choose a smooth cutoff $0\le\chi\le1$ equal to one on $|s-1|\le 3\epsilon_0$ and supported inside $|s-1|<\min(d,1/10)$, with $s=|x|^2/a^2$. Call a center regular in the sense of the classical claim at $\epsilon_0$. For every configuration with distinct sites put

$$
 B_i=\frac{\sum_x\chi(s)(s-1)x}{1+\sum_x\chi(s)},\qquad
 x=x_i-x_j+\lambda,\quad j\ne i,\quad\lambda\in\Lambda .
$$

Each sum ranges over the displayed displacements. The shortest-period assumption excludes own images in the support. The field is periodic, smooth even through collisions and uniformly bounded. Weighted Cauchy–Schwarz, bounded $|x|$ on the support and (5) yield

$$
 \frac1N\sum_i |B_i|^2\le C_1 D .
$$

At a regular site the denominator is locally constant at seven and the six terms all lie on the plateau. Since $\nabla_x\cdot[(s-1)x]=4s-2$ in two dimensions, $\operatorname{div}_i B_i=\sum_{\rm six}(4s-2)/7>1/2$. At an exceptional site the absolute divergence is at most a constant times the number $J_i$ of neighbors within $1.2a$. This follows by the quotient rule, bounded $B_i$, bounded cutoff derivatives and denominator at least one.

It is important to pay for **all** those neighbors, even in a cluster. Write $I$ for the nonregular labels. Section 3 gives $|I|\le C ND$. Some $t\in[1,2]$ has $L(t)\le C ND$ by (2); $m(t)$ is bounded there. Now $J_i\le e^{2(1.2)^2}y_i(t)$, so (3) gives $\sum_{i\in I}J_i\le C ND$. Thus

$$
 \frac1N\sum_i\operatorname{div}_iB_i\ge 1/2-C_2D .
$$

Integration by parts on the configuration torus and Cauchy–Schwarz give

$$
 1/2-C_2\mathcal D\le 2\sqrt{C_1\mathcal D K}.
$$

This holds first for smooth states and then in the kinetic form domain, or directly by the weak derivative of $|\Psi|^2$. For $\mathcal D\le1/(4C_2)$ it implies $\mathcal D K\ge1/(64C_1)$ and hence $\mathcal D+K/(2\ell)\ge 1/\sqrt{32 C_1\ell}$. Larger $\mathcal D$ gives a fixed positive lower bound, sufficient for $\ell\ge1$. This proves (6). The field method builds on the [earlier zero-point work](../../log/2026-12-25-X-dilute-gas-floors-Claude.md). Here the first-shell cost pays for the squared field relative to the exact triangular electrostatic reference.

An extra consequence is that **both** the kinetic energy and the potential excess have this order separately on compatible boxes with shortest period $>3a$. For states of scaled excess at most $C/\sqrt{\ell}$, each nonnegative term is at most that large, and their product is at least $1/(128 C_1\ell)$ for sufficiently large $\ell$. Each must therefore be at least a constant times $1/\sqrt{\ell}$. The square-box trial gives the same conclusion when $N\ge \ell$ and the scaled error above the ground energy is $O(\ell^{-1/2})$. This argument allows neither an exact partition ratio nor a kinetic coefficient to be read off from the power law.

## 3. Check of units by homogeneous strain

This checks the normalization on a Bravais subfamily and is unnecessary for (6)–(7). For $F_\lambda=\operatorname{diag}(e^\lambda,e^{-\lambda})$ the exact expansion is

$$
 w(F_\lambda A)=w_A-\tfrac14 w_A\lambda^2+O(|\lambda|^3).
$$

The area is unchanged. On each sixfold orbit the averages of $\cos(2\theta)$ and $\cos^2(2\theta)$ are $0$ and $1/2$. Expanding the Gaussian through second order therefore gives coefficient $t^2 m''(t)+2t m'(t)$. This operator annihilates $\pi a^2/t$. With $q=m-\pi a^2/t$, integrate $(t^2 q')'$ against $t^{-1/2}$ twice to get $-\tfrac14\int q\,t^{-1/2}dt$. The end terms vanish by the direct and reciprocal bounds above, which also work through three derivatives. The centered numerical curvature approaches $0.4901289473$. A one-sided fit has a cubic contribution, as recorded in the [checks](README.md).
