# A bracket for every maximizer of the energy cost

For nonnegative $g$, every global maximizer of $D(g)$ lies in $(0.69,1.94)$. This bracket follows from the [32,768-site block](TRIAL.md), the [archived bounds and two-site positivity proof](README.md) and a concavity argument. The numerical margin is small. The [rational check](check.py) uses the exact endpoint decimals and never rounds intermediate Jacobi pivots or interpolation bounds to floating point.

## Concavity of the unrestricted energy in squared coupling

Write $q=g^2$. On an open chain of finite length with a fixed particle number, take the matrix element

$$
 Z_\beta(q)=\langle u,0|\exp(-\beta H(\sqrt q))|u,0\rangle
$$

for the unshifted Hamiltonian, the equal positive superposition $u$ of electronic configurations in that sector and the oscillator vacuum. The ordered occupation basis makes every allowed open-chain hop in $-H$ positive. Expand the semigroup in the bounded hopping around the diagonal electronic Hamiltonian. This is a convergent time-ordered series since the latter is bounded below at fixed length and coupling. Each term is a sum over electronic paths with nonnegative weights independent of $q$, multiplied by one forced-oscillator vacuum amplitude for each site.

For a piecewise constant occupation $n(t)$, the oscillator evolution of the vacuum has the form $\exp(A(t))\exp(z(t)b^\dagger)|0\rangle$. Inserting this vector in the imaginary-time equation gives

$$
 \dot z=-z-g n(t),\qquad \dot A=-g n(t) z,\qquad z(0)=A(0)=0.
$$

These coherent vectors belong to the number operator domain. Solve on each constant interval and concatenate. Taking the final vacuum matrix element gives exactly

$$
 \exp\left(q\int_0^\beta dt\int_0^t ds\,n(t)n(s)e^{-(t-s)}\right).
$$

The product over sites is an exponential linear in $q$ in the exponent. Hölder's inequality on the sum and integrals over paths makes $\log Z_\beta$ convex in $q$.

To extract the ground energy, the finite-chain diagonal operator in the occupation basis is a finite direct sum of displaced harmonic oscillator Hamiltonians. Its resolvent is compact and bounded hopping preserves compact resolvent. In oscillator position coordinates one may replace each component of a ground vector by its absolute value. This cannot increase the kinetic form by the modulus gradient inequality. Real diagonal potentials are unchanged and the nonpositive off-diagonal matrix elements cannot increase the energy. A nonnegative ground vector therefore exists and overlaps strictly with $u$ times the everywhere positive Gaussian. The spectral theorem now gives the finite-chain energy as $\lim_{\beta\to\infty}-\log Z_\beta(q)/\beta$. This is concave in $q$. Divide by the length and take the canonical limit to obtain concavity of $E(q)=e_0(\sqrt q)$. Open chains suffice by the bounded seam argument. Adding $q/2$ preserves concavity.

Continuity in $g$ also follows directly for both energy densities. At finite length each energy is an infimum of affine functions of real $g$, with a common form domain. Both finite limiting densities exist for all real $g$ and remain concave in $g$, so both are continuous. The commutator estimate gives $D(g)\to0$, while a positive value is known. Hence a global maximum is attained.

## Bounding the complementary ranges

The 32,768-site trial gives $D(1.5)\ge0.075033661091$. For the exclusions below, the common strict target is $0.075030$.

1. **From 0 through 0.69.** The free half-filled Fermi sea with uniform coherent displacement $-g/2$ gives $e_{\rm sep}\le-2/\pi-q/4$, integrating the occupied dispersion $-2\cos k$. Dropping completed squares gives $E(q)\ge-2/\pi-q/2$. This suffices for $q\le1/4$. From there to $q=0.69^2$, bound $E(q)$ below by the chord between the archived floors at $q=1/4$ and $q=9/4$. The difference from the coherent upper is affine in $q$, so both endpoints suffice. The check proves $2/\pi>0.636619$ using the alternating arctangent series and Machin's identity.

2. **From 1.94 through 2.** Use the chord for $E(q)$ between the archived floors at $9/4$ and 4. Use the scalar upper $-q/2-1/(2q)+0.136/q^3$ for $e_{\rm sep}$. Subtracting the chord gives a decreasing function on this interval. Indeed, dropping the negative derivative of the last term and evaluating $1/(2q^2)$ at $1.94^2$ still leaves a negative derivative bound. The left endpoint passes.

3. **From 2 through 2.8.** For the completed energy $E(q)+q/2$, interpolate the lower bounds $-0.1840572$ at $q=4$ and $-0.113682268$ at $q=3.058^2$. The former is archived and the latter is certified by the same full half-line Jacobi test as in the audit. The second interpolation endpoint lies beyond the interval being bounded. That choice improves the chord in the interior.

   For the separable upper split $4\le q\le7.84$ into 384 closed intervals of length $0.01$. In each take its midpoint $p$, the fixed scalar choice $y=p^2-2$, and $z=2/p^2<1$. The scalar square-root average is bounded below by

   $$
   \left\langle\sqrt{p^2+2\cos(2k)}\right\rangle_k
   \ge p\left(1-\frac1{4p^4}-\frac{15}{64p^8}-\frac{z^6}{1-z}\right)=R_p .
   $$

   Indeed, expand $\sqrt{1+z\cos(2k)}$ through degree five. Odd powers have zero mean and the second and fourth cosine moments are $1/2$ and $3/8$. Subsequent binomial coefficients have absolute value at most one, giving the displayed geometric tail. Thus the completed separable energy is at most $q/4+(p^2-2)/(4q)-R_p/2$. Subtracting the affine lower chord leaves a convex function on the subinterval. The code tests both endpoints of every such interval against the common target.

4. **From 2.8 to infinity.** The dimer certificate gives $D\le0.074700$ throughout this range.

These exclusions leave $(0.69,1.94)$ for all maximizers. They do not imply there is only one local peak, that the maximum occurs at 1.5, or that a thermodynamic phase transition occurs within that interval.
