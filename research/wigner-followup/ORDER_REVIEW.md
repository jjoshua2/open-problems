# Independent review of growing windows and sample peaks

**Verdict — pass under the stated hypotheses.** I checked the [argument](ORDER.md)
with SHA-256 `b79c2393565287f4dddf8b47a328781abfa82d01e5852f528382414e55aef72e`.
I take the classical good-site count and quadratic estimate (5), the quantum
trial bound and the periodic Hessian identity as inputs. The conclusions
concern sample-dependent peaks. The counterexample concerns approximate
states and leaves exact ground states at fixed density open.

**Windows.** Reverse incidence counting works even when a tag appears in
multiple lifts, because only good tags enter the packing bound. A segment
from the tag cannot first enter a distant cell inside the buffer. At its
exit from a good cell both centers are within $a/\sqrt2$ of the crossing.
At any vertex a tying center must belong to the six near neighbors. Each
has an active facet, and only two facets can meet there. The resulting
triangles have no ambiguity and cover the inner square. Unfolding has no
monodromy around an interior vertex since six equilateral sectors meet.
These loops generate the only possible obstruction on the punctured square.

The continuous piecewise affine development lies in $W^{1,2}$. The square
meets the hypotheses of [Friesecke, James and Müller, Theorem 3.1, Eq. (3.1)](https://doi.org/10.1002/cpa.10048).
Rescaling the map and domain together fixes the constant. Triangle areas,
edge multiplicities and the $1/12$ vertex estimate then convert the integral
in (9) to a mean over the window. There are order $R^2$ sites by separation
and coverage of the square inset by $a$. This cancels the $R^2$ from
Poincaré before averaging $S_z$ over tags. The same $Q,t$ work for all six
phases, and the normalized complex variance is exactly $1-I_Y$.

**Optional distinct matches.** The intensity proof only uses assignments
$U(x)\in A$. Even if distinct matches are required, one can exclude another
event of probability $O(R^2D)$. Suppose $U(x)=U(y)$ and $d=|x-y|>0$ for
window sites. Take the axis-aligned rectangle spanning them enlarged by
$d/16$ on all sides. It lies in $\Omega$ since $d\le2\sqrt2R$. The values of
$f=U-Qx$ at the endpoints differ by $d$, so one differs from its rectangle
mean by at least $d/2$. The near-equilateral edge Gram matrices give
$\|\nabla U\|_{\rm op}\le2$ (the ideal largest eigenvalue is $1.5a^2$ and
the actual smallest exceeds $.49a^2$). Thus $f$ is 3-Lipschitz and its deviation
is at least $d/4$ on the endpoint disk of radius $d/16$. The squared integral
is at least $c d^4$. Rectangle Poincaré and (9) bound it above by $Cd^2S_z$.
Consequently $S_z\ge c d^2\ge c(.999a)^2$, and Markov gives the claim.

**Whole cells.** A basis with both lengths $O(\sqrt N)$ and determinant $N$
has inverse norm $O(N^{-1/2})$. Hence each label has bounded multiplicity
in the larger square. The translated overlap is convex with area at least
$cN$. The two developments coincide up to one direct triangular symmetry
throughout it by continuation. Averaging their gradient difference costs
$O(D)$ after division by that area, eliminating the discrete rotation.
The integrated squared position error costs $O(N^2D)$, giving
$|b_p-Qp|^2=O(ND)$ after the same division. Thus $B$ is invertible for
sufficiently small $ND$, and $(B^Tk)\cdot p_j=k\cdot b_{p_j}\in\mathbb Z$.
All six modes are distinct and allowed. Their intensity deficit is $O(ND)$.
The smallness requirement on $N\mathbb E D$ cannot be replaced in this
argument by $\mathbb E D\to0$ alone.

**Counterexample.** Inversion cancels the full periodic first variation.
The inverse-cube sum with the squared displacement factor has inner and
outer shell contributions $O(H^2/m)$ each. In the Fourier product one
coordinate stays in a compact set away from zero uniformly over the
annulus. Its derivative interval has width $O(H/m)$, so eventually at most
one integer needs removing. The cosine preimage costs $O(m\sqrt\delta+1)$
integer sites, including extrema. Monotone increments on the remaining
bounded number of intervals give the stated estimate by summation by parts,
hence amplitude $O(H^{-1/3}+m^{-1})$. The bound for continuous frequencies
uses the specified representatives. For allowed modes periodic wrapping
preserves the phases, and localized displacements add at most $2\pi|k|h$.
With $H=m^{1/4}$ and $r_s=m$ the scaled excess is $O(m^{-1/2})$, whereas
$N=m^2$. This is compatible with the whole-cell smallness restriction.
