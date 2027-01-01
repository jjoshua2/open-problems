# A clipped matrix force and the harmonic coefficient of planar jellium

Research derivation, January 1, 2027. We identify a **limit** under the pinned Gaussian comparison, with no finite density onset. The harmonic expression itself is classical in the physics literature, e.g. [Bonsall and Maradudin (1977), §IV](https://doi.org/10.1103/PhysRevB.15.1959). The issue here is justifying it for the quantum many-body infimum without assuming harmonic fluctuations or a defect-free global crystal. We make no claim of priority.

## Statement

As in [QUANTUM](../../wigner-gaussian/QUANTUM.md), scale lengths by $\ell=\sqrt\pi r_s$, so the period area is $N$. The interaction is planar $1/r$ with mean-zero periodic neutralization and regular self term. Use $-\Delta/2$ in Hartrees. There is no imposed momentum. Let $E_0$ be total ground energy with arbitrary fixed spin counts, $V$ the scaled classical potential, $w_A$ the energy per particle of the density-one triangular lattice $A$, $d$ the shortest scaled period, and $D=V/N-w_A$. In a normalized state,

$$
 \delta=\ell\langle H_{\rm phys}\rangle/N-w_A=\mathbb E D+K/(2\ell),\qquad
 K=N^{-1}\sum_i\|\nabla_i\psi\|_2^2.
$$

With $h(v)=(3\widehat v\widehat v^t-I)/|v|^3$, $\widehat v=v/|v|$, define the infinite triangular Hessian $L$ by

$$
 (Lu)_j=\sum_{v\in A\setminus0} h(v)(u_j-u_{j+v}),\qquad
 B(k)=\sum_{v\ne0}h(v)(1-\cos(2\pi k\cdot v)),\qquad
 b=\int_{\mathbb R^2/A^*}\mathrm{tr}\sqrt{B(k)}\,dk .
$$

Use normalized Haar measure and two-dimensional blocks. All sums converge absolutely. The Gaussian comparison makes each compatible triangular configuration a global classical minimizer. Its finite periodic Hessian is exactly the periodized operator (own-image differences vanish). Testing arbitrarily large lattice supercells shows $B(k)\succeq0$ on a dense set, hence everywhere by continuity.

As $r_s,d\to\infty$,

$$
 \liminf r_s^{3/2}\left(E_0/N-w_A/\ell\right)\ \ge\ b/(2\pi^{3/4}). \tag{1}
$$

There is equality as a **limit** on compatible cells (period sublattices of $A$ up to rotation). It also holds on squares if $N/\ell\to\infty$, and for the dilute limit of either thermodynamic liminf or limsup on squares. We need no fixed-density thermodynamic limit. In the equality regimes every sequence with scaled error above ground $o(\ell^{-1/2})$ has $\sqrt\ell\,\mathbb E D\to b/4$ and $K/(2\sqrt\ell)\to b/4$ separately.

Inputs are [RIGIDITY §§1–4](../../wigner-gaussian/RIGIDITY.md) using the sharp [OpenAI Gaussian minorants](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/GaussianMinorants.lean), [FORCE §1](../../wigner-followup/FORCE.md) and local convergence and tail estimates in [POSITIVE-HESSIAN](../../wigner-followup/POSITIVE-HESSIAN.md). The additional coefficient bounds in RIGIDITY §5 are unnecessary. We do not certify the Lean development here.

## 1. Facts at a uniform tag

Only sequences with bounded $\sqrt\ell\,\delta$ need be considered in the lower bound, hence $\mathbb E D\to0$. Write $g=\nabla V$, $J=\nabla^2V$, and $A_i=\sum_{j\ne i,\lambda}|x_i-x_j+\lambda|^{-3}$ with period images. Diagonal blocks of $J$ sum the incident $h$, off-diagonal blocks are negative image sums. These second derivatives converge absolutely away from collisions, as proved in FORCE. Write $T=\sum_{v\ne0}|v|^{-3}$ on $A$.

* On any fixed ball whose radius avoids lattice shells, the lift about a uniform site tends in probability to the sites of $A$ up to rotation. Take any fixed graph depth and any sufficiently small fixed star tolerance. The probability of encountering a faulty star is $O_{\rm depth,tol}(\mathbb E D)$ by regular-neighbor packing. Develop stars from one edge, accumulating at most a fixed-depth multiple of the tolerance. Distinct nominal sites stay distinct and two paths to the same nominal site agree by separation. Every nominal site in the ball plus a covering buffer is reached at fixed depth. The covering radius excludes extra sites. Diverging $d$ excludes repeated labels on fixed balls.
* The expected sum of $r^{-3}$ beyond distance $R$ at a uniform tag is $O(1/R+\mathbb E D/R^2)$ for $R\ge2$, with own images allowed. Integrate the Gaussian rows with weight $t^{1/2}$ up to $a^2/R^2$, where $a$ is triangular spacing. Each distant pair contributes at least a constant times $r^{-3}$. The triangular rows are $O(1/t)$ there and integrated surplus at most $C\mathbb E D/R^2$ by RIGIDITY (2). Thus $A_i\to T$ in probability.
* $g_i\to0$ in probability. In (F3) of FORCE take $R=1,\tau=1/10$ and fixed $H>0$. The mean of $|u_i|^2/(1+|u_i|^2)$ tends to zero for $u_i=g_i/\max(H,A_i)^{2/3}$. Tightness of $A_i$ suffices.

These assertions hold jointly at every site within any **fixed** distance of a uniform regular tag. Reverse incidences in a period. Each bad site can be within that distance of at most a fixed number of regular tags by separation.

## 2. Keep the matrix sign while controlling every move

Fix $H>T$ and a small fixed $\epsilon>0$. Let $C$ be diagonal in site blocks with scalar blocks $C_i=\chi(A_i/H)\chi(|g_i|/\epsilon)$, using a smooth cutoff in $[0,1]$, one through 1 and zero from 2 on. Put

$$
 M=CJC,\quad f=Cg,\quad y=p(M) f,\quad F=C y,\quad U=C p(M)y
$$

for a fixed real polynomial $p$ satisfying $x p(x)^2\le1$ on $[-8H,8H]$. Every row of $M$ has block norm sum at most $4A_i$ when active, hence at most $8H$, and likewise columns. Thus the same interval bounds its spectrum. Consequently

$$
 g\cdot U=\|y\|^2,\quad U^t J U=y^t p(M) M p(M)y\le\|y\|^2,\quad
 \|F\|^2\le\|y\|^2,\qquad \|U\|\le C_p\|y\|.
$$

The row sum bound on $p(M)$ and $\max_i|f_i|\le2\epsilon$ give $\max_i|U_i|\le C_p\epsilon$. Constants may depend on $H$. Any site that moves has $A_i\le2H$, hence is separated from all other labels and their images by at least $(2H)^{-1/3}$. Along $X-tU$, $0\le t\le1$, all changed distances remain within relative error $O_p(\epsilon)$ for sufficiently small $\epsilon$. Each pair Hessian change has norm at most $C_p\epsilon/r^3$ at original distance $r$. Summing against squared relative motions costs at most $C_p\epsilon\sum_i A_i|U_i|^2\le C'_p\epsilon\|y\|^2$. Taylor expansion along this straight move and $V(X-U)\ge Nw_A$ give

$$
 (1/2-C_p\epsilon)\|y\|^2\le ND . \tag{2}
$$

$M$ can be indefinite away from a lattice. No configurational spectral gap or minimum separation of inactive sites is required.

## 3. Divergence without a hidden factor of volume

Fix the polynomial and cutoffs throughout this step. All estimates are independent of $N$. For a block matrix $R$ let $|R|$ denote the scalar matrix of block norms and let $R'_{ij}=\sum_s\|\partial_s R_{ij}\|$, summing over **all** scalar coordinates. Use the maximum of absolute row and column sum norms. Both $|M|$ and $M'$ are bounded in this norm.

Indeed an active or transitioning cutoff requires $A_i\le2H$ and $|g_i|\le2\epsilon$. There $\sum_s|\partial_s C_i|$ is bounded since the row sum for $J$ is at most $4A_i$ and $\sum r^{-4}\le A_i^{4/3}$. The differentiated Hessian row is bounded in summed norm by $C\sum r^{-4}$ since each image pair depends only on its two endpoints. Every nonzero differentiated term of $C_i J_{ij} C_j$ requires both rows to be active or transitioning. This proves both bounds by symmetry. They extend to $P=p(M)$ by the product rule $(RS)'\le R'|S|+|R|S'$. The fields $Cg,CJC$ and $F$ extend smoothly through collisions at fixed volume. Cutoffs for colliding labels vanish on a neighborhood, and quantities involving only noncolliding rows remain smooth there, including their interactions with colliding labels.

Differentiating $F=CP Cg$ gives $\mathrm{Tr}(PM)$ when derivatives hit $g$. The three other contributions to the divergence in absolute value sum to at most

$$
 C_{p,\epsilon,H}\left(\sum_i |y_i|+\sum_i |f_i|+
 \sum_{j:\,\nabla C_j\ne0}|g_j|\right).
$$

For the outer cutoff use the summed derivative times $|y_i|$, for the differentiated polynomial sum $P'_{ij}|f_j|$ over $i,j$, and for the inner cutoff sum $|P_{ij}|\sum_s|\partial_s C_j|\,|g_j|$. These estimates enlarge the diagonal contraction. Divided by $N$ their expectations tend to zero by (2), boundedness of $f$ per site and §1, since the fraction of transitioning sites vanishes. Thus

$$
 \frac1N\mathbb E\mathrm{Tr}(PM)+o(1)
 =\frac1N\mathbb E\,\mathrm{div} F
 \le 2\sqrt{K\,\mathbb E D/(1/2-C_p\epsilon)}
 \tag{3}
$$

by integration by parts and Cauchy–Schwarz with (2). Spin and mixtures obey the same inequality.

## 4. Recovering the trace of the square root

For any fixed polynomial $q$,

$$
 \lim N^{-1}\mathbb E\mathrm{Tr}\, q(M)
 =\int \mathrm{tr}\,q(B(k))\,dk .\tag{4}
$$

For proof truncate the image terms **in $J$ only** at a fixed radius $R$ between shells, retaining the original cutoffs. Norms of the clipped truncated matrix are still bounded by $8H$. The expected sum of block norms of the difference divided by $N$ is $O(1/R+\mathbb E D/R^2)$ by §1. Telescoping powers with the uniform row and column bounds gives the same error times a polynomial-dependent constant for normalized traces. At fixed $R$ a diagonal power of degree $m$ needs only the radius $(m+1)R$ neighborhood. By §1 its block trace converges in probability to the triangular value. All relevant cutoffs equal one with probability tending to one, and a common rotation conjugates the blocks, leaving the trace unchanged. Boundedness gives convergence of expectations. On $A$ the diagonal block is the Fourier average, and absolute summability permits removing truncation. This proves (4) without forming a common lattice across the sample.

Apply (4) with $q(x)=xp(x)$, then take $\epsilon\downarrow0$ **after** the sequence limit in (3). Approximate $(\max(x,0)+s)^{-1/2}$ uniformly on $[-8H,8H]$ by polynomials for each $s>0$. The constraint $xp^2\le1$ allows sufficiently close approximants since the target has strict slack for $s>0$. Send the approximation error to zero and then $s\downarrow0$. The limiting symbol is positive semidefinite, so $\int\mathrm{tr}(B p(B))\to b$. Hence

$$
 \liminf K\,\mathbb E D\ge b^2/8,\qquad
 \liminf \sqrt\ell\,\delta\ge b/2
$$

by the arithmetic-geometric mean inequality. This gives (1), and saturation forces the two equal contributions stated above.

## 5. Matching upper bound by correlated blocks

For compatible periods use all triangular sites as centers. In a square use the construction of [QUANTUM §1](../../wigner-gaussian/QUANTUM.md). Map a triangular supercell rectangle onto the square by a linear $I+O(N^{-1/2})$ map, and delete $O(\sqrt N)$ sites to leave exactly $N$. Some such subset has classical energy per site at most $w_A+O(N^{-1/2})$ by the fixed-size averaging identity there. In either case the centers have uniformly positive separation and hence uniform inverse-cube and inverse-fourth-power row sums by packing.

Fix $m$ and tile the undistorted plane by blocks $Q_m$ of $m$ by $m$ sites in primitive lattice coordinates. Keep complete blocks inside a fundamental domain and treat all leftovers as singleton blocks. For compatible cells use the Voronoi domain of the period lattice with ties resolved uniquely. Its inradius is $d/2$, so its perimeter is at most $4N/d$ by summing triangles from the origin. A fixed-width boundary strip thus contains $o(N)$ sites by packing, even for very long cells. For squares work inside the original rectangle, discarding also blocks hit by deletions. Only $o(N)$ sites are singletons for fixed $m$. They can use any fixed compact centered smooth orbital.

Let $L_m$ be the **principal compression** of $L$ to $Q_m$, retaining the full diagonal. For displacements $x_j=x_j^0+\ell^{-1/4}z_j$ use on each complete block a real normalized smooth compactly supported function of its $2m^2$ coordinates, even under simultaneous inversion. Choose its oscillator energy for
$(-\Delta_z+z^tL_m z)/2$ within $\gamma m^2$ of $\mathrm{Tr}\sqrt{L_m}/2$. Diagonalize, take ground Gaussians for positive modes and broad low-gradient even states for any zero modes, then approximate by compact cutoffs. Take the product across blocks including the normalization Jacobian. Eventually the per-site displacement supports are disjoint after rescaling. Assign any prescribed spin counts and antisymmetrize within spins. Permuted supports are disjoint with gaps, so normalized energy and symmetric position statistics are unchanged.

Taylor expansion about the centers has zero mean linear term, including on the imperfect array, since each displacement has zero mean. The third-order remainder per particle is $O_{m,\gamma}(\ell^{-3/4})$ by the inverse-fourth-power bound. The kinetic and quadratic terms have common factor $\ell^{-1/2}$ and the exact kinetic form in the $z$ variables. Off-block quadratic cross terms have zero expectation by independence and centering. The within-block physical Hessians agree on average with $L_m$ up to $o(1)$ as $d\to\infty$. Indeed truncate at fixed radius $R$. Away from the fundamental boundary and the deleted sites the local sums converge to the ideal sums. At most $o(N)$ centers for fixed $R,m$ are within that buffer. Own-image and other-copy terms do not enter at fixed range for large $d$. Uniform inverse-cube tails are $O(1/R)$ by packing. Bounded block moments at fixed $m,\gamma$ suffice. Singletons cost a vanishing fraction after multiplying by $\sqrt\ell$.

Thus the upper limit of $\sqrt\ell\,\delta_0$ is at most
$\mathrm{Tr}\sqrt{L_m}/(2m^2)+\gamma$ when the scaled classical error times $\sqrt\ell$ tends to zero. As $m\to\infty$ the normalized trace tends to $b$. First use finite-range truncation and polynomials, for which only a boundary fraction differs from the infinite lattice diagonal. Then use uniform operator norm convergence of the truncation, and uniformly approximate the square root on the common nonnegative spectral interval of the actual compressions. Finally send $\gamma\downarrow0$. For the iterated square limits take diagonal sequences realizing the respective inner limits with $N/\ell\to\infty$. This proves the matching upper bound.

The result addresses energy and its kinetic and potential components. Neither an exact finite ground energy nor crystallization at fixed density follows.
