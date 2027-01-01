# Arbitrarily small local tolerances from the announced calibration

The area truncation works. The same hypotheses also give a linear rate for every fixed tolerance via the exact large-triangle formula. This removes the ambiguity about the separation constant in Theorem 2.9(i). All conclusions here are conditional on the calibration inputs below.

## Inputs and scope

References are to [Muratov and Simon, arXiv:2612.00414v1](https://arxiv.org/pdf/2612.00414v1). Fix $d_0=1/\sqrt{8\pi}$ as in Proposition 3.9. Assume the comparison construction and scalar formulas of Section 3, the matching identities and signs of Lemma 3.8, and Proposition 3.10 for every $d\ge d_0$. In particular, the lower comparison $Nw\ge\sum I(T,\sigma)$ must apply to any separated configuration. Equation (3.47) is displayed for a minimizer. Its first inequality comes from Lemma 3.4, which allows arbitrary distinct configurations, together with the admissible comparison of Lemma 3.6 and the signed decomposition (3.23)–(3.24). No minimizing property enters this construction. The remaining inequalities use the lower cut on $d$ and the geometry of the tessellation. These are assumed analytic and computer-assisted inputs. Theorem 2.9, Remark 3.11 and separate minimality of the triangular lattice are not needed.

For clarity, the signed sum identity for non-minimizers uses only radial geometry. On an edge with an exterior foot, both triangles use the same radial endpoint $t(\phi)=d\sec\phi$ up to the smaller opening angle. Their profiles coincide there by (3.18), so subtracting the smaller sector removes exactly the excess part of the larger one. The same cancellation holds for the angle-linear singular counterterm. Positive pairs tile their angular sector. Along each common cell edge the endpoint is equidistant from the two generators, so the profiles agree at the edge by the construction following Lemma 3.6. With the stated regularity these are admissible in (3.17).

Use the [relocation and packing argument](README.md) on a large rectangular torus. After $m$ moves all lifted generators have separation at least $2d_0$, including periodic copies for sufficiently large shortest period. Thus every cell contains its centered disk of radius $d_0$, every decomposition triangle has $d\ge d_0$, and the excess satisfies $E\ge E'+m/600$.

## Positive triangles and signed pairs

Suppress the stars on $(\alpha,\beta,\gamma)=\xi^*$, where $\gamma<0$. For a positive triangle with $\phi=\arctan(h/d)$ write

$$
 W(d,h)=\alpha dh/2+\beta\phi+\gamma/2,\qquad
 F(d,h)=I(d,h)-W(d,h).
$$

Here $I(d,h)$ uses positive orientation and extends continuously to zero by (3.24), (3.30). The scalar $F$ in this note is a triangle deficit. By (3.2) the constant $\gamma/2$ is **independent of the sign**. Thus $I(d,0)=0$, $W(d,0)=\gamma/2$, and $F(d,0)=-\gamma/2>0$. Proposition 3.10(i) makes $F$ nonnegative with unique zero at $(d_*,h_*)=(12^{-1/4},12^{-1/4}/\sqrt3)$.

If a perpendicular foot lies outside the edge, combine the positive and negative pieces as in (3.46). Their deficit is

$$
 P(d,h_0,h_1)=F(d,h_1)-F(d,h_0)-\gamma,\qquad 0\le h_0\le h_1.
$$

Proposition 3.10(ii) gives strict positivity in the open range $0<h_0<h_1$. On the diagonal it equals $-\gamma$. At $h_0=0$ it is $F(d,h_1)-\gamma/2\ge-\gamma/2$. This verifies every boundary of the signed-pair domain. A foot at an endpoint also works by treating the zero piece as a separate degenerate triangle.

By (3.15), (3.41) and the comparison in (3.47), $E'$ dominates the sum of the individual positive or degenerate deficits and combined signed-pair deficits, counted per repaired cell. The extra term $-2\gamma\sum_v(\deg v-3)$ is nonnegative. In particular $E'\ge0$ and the original $E$ is nonnegative as well.

## Compact argument with area truncation

Prescribe any fixed positive support and angular tolerances. Shrink them as needed to at most $.1d_*$ and $\pi/30$. Choose an open neighborhood $U$ of $(d_*,h_*)$ small enough that the support tolerance holds and $|\phi-\pi/6|<\epsilon$, where $\epsilon$ is smaller than both half the angular tolerance and $\pi/42$. Take $U$ disjoint from $h=0$.

If all triangles are positive and in $U$, each of the $J$ edges subtends two opening angles. Their sum over all edges is $2\pi$. The bounds $\phi_1+\phi_2\in(\pi/3-2\epsilon,\pi/3+2\epsilon)$ on each edge exclude $J\le5$ and $J\ge7$ by summation, hence $J=6$. The gap between consecutive normals is the sum of the two opening angles meeting the common vertex, since both feet are interior. This establishes the desired geometric event, including the feet. By further shrinking $U$ one controls the two half-edge lengths and vertex radii too.

A cell extending to distance $M$ has area at least $d_0M$. Take the triangle formed by that point and a perpendicular centered diameter of the contained disk. Areas of the lifted cells sum to $N$ per period, so the number of such cells is at most $N/(d_0M)$. On every remaining cell, $d\le M$ and $h\le M$ by Pythagoras, even for an external foot. Compactness gives a strictly positive lower bound $g_M$ on $F$ outside $U$ and on $P$ throughout the closed ordered domain at these cutoffs. No bound on the number of sides is needed. Any bad bounded cell contains one of these deficits. Applying Section 4 of the accompanying review gives

$$
 \frac{B}{N}\le \frac1{d_0M}+
       \max\{15600,g_M^{-1}\}\frac EN .
$$

After averaging, take the limit of vanishing expected excess per point at fixed $M$, then let $M\to\infty$. This already proves convergence in probability for each prescribed tolerance.

## Stronger bound from the exact large-triangle formula

A direct argument removes the area term. Let $T=\sqrt{d_*^2+h_*^2}=2d_*/\sqrt3$ be the regular circumradius and $t=\sqrt{d^2+h^2}$. By (3.20), (3.27)–(3.28) and the end of Section 3.2.3, for $t\ge T$ one has $e(t)=0$ and $f(t)=A t^2+B_0$. Indeed the continuation is independent of $t$ at fixed radial argument and is constant in radius beyond $T$, leaving only integration of a constant times the radial area weight. By continuity the endpoint is included.

Differentiate (3.30) in the upper angle at fixed $d$, using $\partial_h\phi=d/t^2$. For $t\ge T$,

$$
 \partial_h F(d,h)
 =d\left(A-\frac{\alpha}{2}+
 \frac{B_0+w_\triangle/\pi-\beta}{t^2}\right)
 =d\,k\left(1-\frac{T^2}{t^2}\right),\qquad k=A-\alpha/2 .
$$

The second equality follows from $\partial_h F(d_*,h_*)=0$ by (3.40). Necessarily $k>0$. At $d=d_*$, $F(d_*,h_*)=0$. A negative $k$ would give negative deficits for $h>h_*$, and zero $k$ would give further zeros. Both contradict Proposition 3.10(i).

Thus $F$ is nondecreasing in $h$ throughout the tail $t\ge T$. Shrink $U$ so $U\subset\{t<2T\}$. The following reductions give uniform gaps without an unbounded compactness assumption.

- If $d\ge T$, then $F(d,h)\ge F(d,0)=-\gamma/2$ and $P\ge-\gamma$ by monotonicity.
- For $d_0\le d\le T$ and $h\ge2T$, $F(d,h)\ge F(d,2T)$, whose arguments are outside $U$. Otherwise take the minimum on $[d_0,T]\times[0,2T]$ outside $U$.
- For $d_0\le d\le T$, if $h_0\ge2T$ then $P\ge-\gamma$. If $h_0\le2T<h_1$, lowering $h_1$ to $2T$ cannot increase $P$. The remaining ordered region $0\le h_0\le h_1\le2T$ is compact with strictly positive gap, including the boundary cases checked above.

Taking the smallest of these positive bounds gives $g(U)>0$ for all relevant defects. Restoring the original labels therefore yields the stronger estimate

$$
 B\le \max\{15600,g(U)^{-1}\}E.
$$

In the sector and scaling of the accompanying review, the probability of failing the prescribed test is at most $\max\{15600,g(U)^{-1}\}(9/\sqrt{r_s}+\eta)$ for $r_s\ge625$, capped at one. The gap may shrink with the tolerance. No numerical value for it or claim about long-range orientation follows. The local conclusion holds conditional on the stated calibration, with no appeal to the unspecified constants of Theorem 2.9.
