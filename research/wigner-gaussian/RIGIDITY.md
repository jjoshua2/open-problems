# How a global energy bound controls individual neighborhoods

Research proof for review, 2027-01-01. [Inputs and checks](README.md) · [Quantum application](QUANTUM.md)

## Claim

Let $X$ be the periodic lift of $N$ distinct points in any planar period cell of area $N$. Set $b=\sqrt3/2$, $a=1/\sqrt b$ and let $A$ be the triangular lattice of density one, with spacing $a$. Distances below count all images, including nonzero translates of the tagged point. Let $w$ be the standard neutralized planar $1/r$ energy per particle **including the regular self term**, and $D=w(X)-w(A)$.

For $0<\epsilon\le10^{-3}$, call a site regular if it has precisely six neighbors at distances in $a(1-\epsilon,1+\epsilon)$, with all other distances greater than $\sqrt2 a$. Call it good if it and those six neighbors are regular. Then

$$
 D\ge 0,\qquad
 \frac{\#\{\text{sites not good}\}}{N}\le C_\epsilon D .
$$

At every good site the Voronoi cell has exactly six facets. The outward normal gaps differ from $\pi/3$ by at most $20\epsilon$ radians. All supports are within $\epsilon a/2$ of $a/2$ and each perpendicular lands in the relative interior of its facet. For shortest period $>2(1+\epsilon)a$ these six are distinct other labels. For any smaller target tolerance choose a smaller $\epsilon$. The constant is uniform in $N$ and shape, but can be enormous.

Only the sharp Gaussian minorant theorem in [OpenAI's atomic paper](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026/paper.pdf) is needed for this result. Sections 1–4 give the argument. Section 5 obtains a quadratic estimate from the **additional explicit construction** in the [solution module](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/GaussianMinorants.lean). Neither argument uses the signed Voronoi calibration in Muratov–Simon. This is a mathematical reduction to a cited theorem, with no claim of a local Lean verification.

## 1. Keep the Gaussian discrepancies nonnegative

For $s(x)=b|x|^2$ and $g_t(x)=e^{-t s(x)}$, put

$$
 y_i(t)=\sum_{x\in X\setminus\{x_i\}}g_t(x_i-x),\quad
 m(t)=\sum_{x\in A\setminus\{0\}}g_t(x),\quad
 L(t)=\sum_i(y_i(t)-m(t)).
$$

The sums over $i$ use one representative per label. With the Fourier convention $e^{-2\pi i k\cdot x}$, the cited theorem at $\alpha=bt/\pi$ gives a real radial Schwartz function $f\le g_t$ with nonnegative Fourier transform, equality at nonzero sites of $A$, and Fourier zeros on the nonzero dual lattice of $A$. Hence $\widehat f(0)=f(0)+m(t)$ by Poisson summation. Write $\Lambda$ for the periods of $X$. The real symmetric matrix

$$
 H_{ij}=\sum_{\lambda\in\Lambda}f(x_i-x_j+\lambda)-\widehat f(0)/N
$$

is positive semidefinite. Its Fourier expansion is a sum of outer products of phase vectors with weights $\widehat f(k)/N$ for $0\ne k\in\Lambda^*$. With $p_i$ the sum of $g_t-f$ over all neighbors of site $i$ except its origin,

$$
 y_i-m=p_i+(H{\bf1})_i,\qquad
 L=\sum_i p_i+{\bf1}^{T}H{\bf1}\ge0. \tag{1}
$$

The direct-space part alone cannot detect a missing first shell. The row of the positive matrix accounts for the missing information.

The neutralized identity in these units is

$$
 w(X)=\frac{1}{2a\sqrt\pi}\int_0^\infty
 \left(\frac1N\sum_i y_i(t)-\frac{\pi a^2}{t}\right)\frac{dt}{\sqrt t},
 \qquad
 D=\frac{1}{2a\sqrt\pi N}\int_0^\infty L(t)\frac{dt}{\sqrt t}. \tag{2}
$$

Indeed $1/|x|$ is the indicated Gaussian integral without the pair factor $1/2$. For each periodized Gaussian subtract its mean $\pi a^2/(Nt)$ and remove only the singular direct self Gaussian. Summing all ordered pairs yields the displayed background. At zero the bracket is $-1$ plus exponentially small reciprocal terms times $1/t$ by Poisson summation. At infinity the off-origin Gaussian sum decays exponentially and the background is integrable with the weight shown. Splitting the integral at a finite scale also identifies the kernel: each nonzero dual frequency has coefficient $1/(N|k|)$ after integration, the constant mode vanishes, and subtracting $1/|x|$ at the origin before taking the limit gives the regular self value. The same calculation for $A$ proves the difference formula. This avoids applying a short-range comparison to a divergent unneutralized sum. The measurable function in (2) uses only Gaussians, so no measurable choice of minorants is needed.

## 2. Localize to any subset, even in a cluster

Fix $t$ and a subset $B$ of $n$ labels, selected in any way. Write $X_B=\sum_{i\in B}(1+y_i)$ and $v={\bf1}_B$. Dropping the subtracted constant, using $f\le g_t$, then extending the inner sum of nonnegative Gaussians to all labels gives $0\le v^THv\le X_B$. By Cauchy–Schwarz in $H$ and (1),

$$
 \left|\sum_{i\in B}(y_i-m)\right|\le L+\sqrt{L X_B},
 \qquad X_B\le 2(1+m)n+3L. \tag{3}
$$

The second follows by $2\sqrt{LX_B}\le L+X_B$. If all deviations have the same sign and magnitude at least $\rho\in(0,1]$, then

$$
 \rho n\le 3L+\sqrt{2(1+m)nL}
 \le 3L+\rho n/2+(1+m)L/\rho .
$$

For $m\le7$, the two signs together therefore account for at most $44L/\rho^2$ sites. In particular a small positive global excess cannot hide many local deficits by cancellation. No lower bound on the closest pair was used.

## 3. Three local moments count six neighbors

Take $T=\log(100/\epsilon)>11$. Some $t\in[T,T+1]$ satisfies

$$
 L(t)+L(2t)+L(3t)\le 10\sqrt{T+1}\,ND .
$$

Integrate on this interval, substitute $u=jt$ and use (2), since $2a\sqrt\pi\sum_{j=1}^3 j^{-1/2}<10$. On $A$ the integer squared lengths $s=m_1^2+m_1m_2+m_2^2$ start with six ones and then threes. At level $k\ge3$ there are at most $(2\sqrt{2k}+1)^2\le16k$ possibilities. Thus for $v\ge T$,

$$
 0\le e^v m(v)-6\le64 e^{-2v}.
$$

This follows by summing $16\sum_{k\ge3}k q^{k-1}$ at $q=e^{-v}\le1/10$ with $q^2$ factored out.

Use (3) with $\rho_j=e^{-jt}\epsilon^2/100$. Except for at most

$$
 K_\epsilon ND,\qquad
 K_\epsilon=440\sqrt{T+1}\,10^4\epsilon^{-4}\exp(6(T+1)),
$$

labels, all three scaled sums $S_j=e^{jt}y_i(jt)$ differ from $e^{jt}m(jt)$ by at most $\epsilon^2/100$. At one such site put $u=e^{-t(s-1)}$ for each neighbor. Then $S_j=\sum u^j$ and

$$
 \sum u(u-1)^2=S_3-2S_2+S_1
 \le(4/100+128/100^2)\epsilon^2<.06\epsilon^2.
$$

Every $u\ge1/2$ has $|u-1|<\epsilon$, hence $|s-1|<2\epsilon/t$ and $||x|/a-1|<\epsilon$ for the displacement $x$. All remaining $u$ together sum to less than $.24\epsilon^2$. This is less than $e^{-(T+1)}=\epsilon/(100e)$, so every remaining $s>2$. Finally $6-\epsilon^2/100\le S_1\le 6+.0164\epsilon^2$. Five or fewer near terms are insufficient, and seven exceed the upper limit. This proves regularity outside the exceptional set.

## 4. Pass to the diagram

Each nonregular point has at most nine regular sites within $(1+\epsilon)a$, counting lifts. Disjoint disks of radius $(1-\epsilon)a/2$ around such sites fit in a disk whose area ratio is $(1+2(1+\epsilon)/(1-\epsilon))^2<10$. Reverse the incidences in one period. Hence $C_\epsilon=10K_\epsilon$ suffices.

At a good site consecutive neighbor vectors enclose a positive angular gap $\theta$ in cyclic order. The neighbors are separated by at least $(1-\epsilon)a$. Projecting both onto the circle of radius $a$ changes their distance by at most $2\epsilon a$. Thus $2\sin(\theta/2)\ge1-3\epsilon$. The derivative of the left side is at least $3/4$ up to $\pi/3$, so $\theta\ge\pi/3-4\epsilon$. Summing all six gives $\theta\le\pi/3+20\epsilon$. The six bisectors enclose a polygon of circumradius at most

$$
 \frac{a(1+\epsilon)}{2\cos(\pi/6+10\epsilon)}<\frac{a}{\sqrt2}.
$$

No other neighbor can cut it. The foot on each bisector satisfies every other inequality strictly since $(1+\epsilon)\cos(\pi/3-4\epsilon)<1-\epsilon$. All six facets are genuine. This proves the claim, including ties outside the shell. At $D=0$, sending $\epsilon$ to zero gives exact triangular stars everywhere. One edge fixes the six directions at its ends, so propagation includes an entire triangular lattice. Its covering radius is $a/\sqrt3<a$, leaving no room for extra points. Equality forces a rigid copy of $A$.

### Other Riesz exponents

The proof through Section 4 uses only the nonnegative scale deficits and a positive lower bound on the integration weight on each compact subinterval of $(0,\infty)$. In particular the same defect estimate holds with $D$ replaced by the neutralized $|x|^{-p}$ excess at unit density for each fixed $0<p<2$. In (2) use $t^{p/2-1}dt/[2 a^p\Gamma(p/2)]$ in place of $t^{-1/2}dt/(2a\sqrt\pi)$. Both ends converge in this range. The scale-selection constant changes. This extension concerns the classical periodic energy only.

## 5. Quadratic cost near the first shell

Here we use the extra coefficient bounds in OpenAI's `AtomicConstruction`, with [definitions in Basic.lean](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/Basic.lean). We spell out the needed uniformity, since a pointwise minorant by itself gives no uniform curvature bound.

Write $F_t(s)=f(a\sqrt{s},0)$ and take $\alpha=bt/\pi\ge1$. The construction gives, for all sufficiently large $t$,

$$
 \sup_{1/2\le s\le3/2}|F_t''(s)|\le C t e^{-t}. \tag{4}
$$

To see this, the parameter $z=1/(t-\pi h)$ with $h=17/50$. The denominator is $Q(1)z\exp(1/z)$, with fixed nonzero $Q(1)$ from the double sine-product zero at 1. Equivalently its nonvanishing follows from the construction formula and the positive first contact. Its reciprocal is $O(t e^{-t})$. The numerator is one input plus the Fourier transform of a second input. In each:

- The finite coefficients are fixed linear combinations of bounded entries $1,z,e^{-k/z},ze^{-k/z}$ for $k=2,3,6$, with bounded additive corrections. The finite basis functions are fixed trigonometric polynomials of $s$.
- The tail uses the periodic trigonometric polynomial $P$ and the first two divided differences at nodes $n$ with $P(n)=P'(n)=0$. On the real axis the two functions are $P(s)/(s-n)$ and $P(s)/(s-n)^2$ with removable values. Their derivatives through order two are uniformly bounded in $s,n$. For $|s-n|\ge1$ differentiate directly, and for $|s-n|\le1$ use Taylor's integral formula and the first four bounded derivatives of $P$. The coefficient sum in absolute value is uniformly bounded by the cited construction.
- These inputs have envelopes $C e^{-\pi h s}$ on $s\ge0$, also after up to two scalar derivatives, since the other decay parameter is $27/50$. For the Fourier input this gives a uniform absolute spatial moment bound through order two. Differentiation of its transform up to order two is therefore uniformly bounded, as is composition with $s\mapsto(a\sqrt{s},0)$ on the displayed interval.

This proves (4) without differentiating in $t$. Choose a sufficiently large **fixed** $U$ and $U\le t\le U+1$. For $|s-1|\le d=1/(U+1)$ the Gaussian second derivative is at least $t^2e^{-t-1}$. It dominates (4) by a factor of at least two for large $U$. The slack has value and first derivative zero at 1 by tangency. Consequently $e^{-ts}-F_t(s)\ge c_U(s-1)^2$ on this band with a common $c_U>0$. By (1) and integration over this unit interval in (2),

$$
 \frac1N\sum_i\sum_{x\in X\setminus\{x_i\},\ |s(x_i-x)-1|\le d}
 (s(x_i-x)-1)^2\le C D. \tag{5}
$$

In particular, fix $\epsilon_0<\min(10^{-3},d/4)$. For $\epsilon_0$-good centers, (5) controls the sum of squared deviations of the six radii. It also controls the squared angular errors. Indeed the chord between consecutive neighbors has length at most $a[2\sin(\pi/6+10\epsilon_0)+2\epsilon_0]<\sqrt2 a$. Since both neighbors are regular, the chord is another first-shell edge. The cosine law has bounded first derivatives for the angle as a function of the three lengths divided by $a$ on this near-equilateral cube. A given directed chord has at most six possible such centers, by regularity at its first endpoint. Summing squares and charging the $O(ND)$ other centers a unit penalty gives a mean squared shape loss $O(D)$, with failure probability $O(D/\delta^2)$ at small radius and angle tolerance $\delta$. No numerical value for the resulting constant is claimed.
