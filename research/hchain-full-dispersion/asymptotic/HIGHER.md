# A three-atom contribution and a uniform four-term binding bound

Consider the open, neutral, equally spaced continuum hydrogen chain of the [finite calculation](../README.md), in atomic units. The proton separation is R, N is positive and even, the spin populations are equal and nuclear repulsion is included. Write

$$
D_N(R)=-N/2-E_0,\qquad S_p(N)=\sum_{h=1}^{N-1}\frac{N-h}{h^p},
\qquad T(N)=\sum_{i<j<k}\frac{1}{[(j-i)(k-j)(k-i)]^3}.
$$

For all sufficiently large R, with one constant C independent of N, the following variational inequality holds.

$$
\boxed{
D_N(R)\ \ge\frac{a_6 S_6(N)}{R^6}
+\frac{a_8 S_8(N)}{R^8}
+\frac{b_9 T(N)}{R^9}
+\frac{a_{10} S_{10}(N)}{R^{10}}
-\frac{C N}{R^{11}}.}
$$

The first two coefficients are the [previous isolated responses](ASYMPTOTIC.md). The additional coefficients have the following rational enclosures.

| Quantity | Lower | Upper |
|---|---:|---:|
| Collinear triple coefficient $b_9$ | 43.2849281 | 43.2849300 |
| Pair coefficient $a_{10}$ | 3285.82841496742169 | 3285.82841496742171 |
| $\tau=\lim_{N\to\infty} T(N)/N$ | 0.1361509247534 | 0.1361509247539 |
| $b_9\tau$ | 5.89328298 | 5.89328325 |

The triple contribution **increases the guaranteed binding**. It vanishes at N=2. A consecutive triple contributes $b_9/(8R^9)$, and longer triples also contribute. In particular for arbitrary even N tending to infinity as R tends to infinity,

$$
\liminf\frac{R^9}{N}\left[D_N(R)-\frac{a_6 S_6(N)}{R^6}-\frac{a_8 S_8(N)}{R^8}\right]
\ge b_9\tau.
$$

Use the exact responses and the finite sums in this subtraction. Rounding down the subtracted coefficients could make the claim vacuous. The inequality controls a trial energy on the full chain. It leaves open the reverse bound, the exact expansion of the ground energy, the existence of a thermodynamic limit and the onset radius. The fixed R=10,15 calculations remain separate. No novelty is claimed for the isolated dispersion constants.

## One normalized trial across the whole chain

Use coordinates relative to the assigned nuclei. At site i let $A_i=-\Delta/2-1/|x_i|+1/2$, with normalized ground orbital $\phi$. For $i<j$ put $d=(j-i)R$, $x=x_i$, $y=x_j$ and $e$ the positive axial unit vector. The neutral interaction between the two assignments is

$$
W_{ij}=F(de+y-x)-F(de-x)-F(de+y)+F(de),\quad F(t)=1/|t|.
$$

For positive integers l and m define $B_{lm}=\nabla^{l+m}F(e)[(-x)^l,y^m]/(l!m!)$, with repeated vector slots in the derivative. The terms are $B_{lm}/d^{l+m+1}$. Taylor expansion here is grouped by total degree. It starts with $B_{11}=x^T J y$, $J=\operatorname{diag}(1,1,-2)$. Each $B_{lm}$ is separately harmonic, of angular degrees l and m. Define

$$
K=A_i+A_j,\quad f_p=\phi(x)\phi(y)\sum_{l+m=p-1} B_{lm},\quad
u_p=K^{-1} f_p,\quad a_{2p}=\langle f_p,u_p\rangle,\qquad p=3,4,5.
$$

Inverses are on the specified angular channels. Both sites are orthogonal to their atomic ground states, so $K\ge 3/4$ there by the hydrogen spectrum. The [weighted estimate](ASYMPTOTIC.md) applies unchanged to $f_5$, since all three forcings are polynomials times the base product. In particular the responses and their first derivatives are exponentially localized.

Choose smooth radial cutoffs $\chi$ equal to one up to R/8 and zero from R/4, with first and second derivatives bounded by constants times $R^{-1}$ and $R^{-2}$. Set $g=\chi\phi/\|\chi\phi\|$, $G=g^{\otimes N}$ and

$$
v_{ij}=\chi(x)\chi(y)\sum_{p=3}^5 d^{-p} u_p,\qquad
S_{ij}=|gg\rangle\langle v_{ij}|-|v_{ij}\rangle\langle gg|,\qquad
S=\sum_{i<j}S_{ij}.
$$

Each pair map acts as the identity on spectators. The trial is $\exp(S)G$. It is exactly normalized because S is bounded and skew-adjoint at each finite N. The product of the support balls is invariant under each pair map, hence also under the exponential. Assign N/2 electron labels to each spin, project onto antisymmetry within each species and normalize. Distinct permutations have disjoint supports with positive separation, so projection leaves the physical Rayleigh quotient unchanged. This uses the permutation-invariant physical Hamiltonian before any auxiliary operator substitutions. The exponential includes disjoint simultaneous excitations. Consequently we can work without cutting the chain into blocks.

## Uniform remainder, including the kinetic operator

Work on the full product of Euclidean spaces. No derivative acts on a sharp spatial boundary. Write $Q_i=1-|g\rangle\langle g|$ and $A=\sum_i Q_i A_i Q_i$. Since $\|A_i g\|=O(e^{-cR})$, this changes the atomic sum by a bounded operator of norm $O(Ne^{-cR})$ and gives $AG=0$. To define W, sum the pair interactions multiplied by indicators of both radius-R/4 balls. This bounded extension agrees with the original interaction on the trial before projection. Therefore $H=A+W$ suffices for the shifted numerator, up to the exponentially small atomic error.

Here are details ensuring that a large number of atoms does not invalidate the expansion.

* $K u_p=f_p$ in the operator domain. The cutoff commutator consists of a bounded first derivative of the cutoff times a gradient and a bounded Laplacian of the cutoff times the response. Both are exponentially small in $L^2$ by the weighted estimate. Thus $\|v_{ij}\|+\|K v_{ij}\|\le C_1 d^{-3}$. The same bound holds with $\||x|v_{ij}\|$ or $\||y|v_{ij}\|$ added. The local atomic commutator $[A,S_{ij}]$ is a sum of rank-one terms on that pair, of norm at most $C_2d^{-3}$. Indeed the pair operator acts on the ket or the bra, and spectator operators commute. These identities hold first on the algebraic tensor product of one-site operator cores, a core for the sum by spectral truncation of the commuting one-site operators. Closure gives preservation of the domain by each pair map. At each finite N, S is therefore bounded in the graph norm too. Its exponential permits differentiation of the conjugated atomic expectation, with bounded commutators starting at the first derivative.
* By integrating the mixed Hessian on the support balls, $|W_{ij}|\le C_3|x||y|d^{-3}$. For any pair f meeting the pair $e'=(i,j)$, one shared coordinate in $W_{ij}S_f$ has a uniformly bounded first radial moment in the operator-norm sense $\||x_s|S_f\|\le C_4d_f^{-3}$ for $s\in e'\cap f$. Bound the other radius by R/4. Taking adjoints gives the same estimate for $S_f W_{ij}$. Hence $\|[W_{ij},S_f]\|\le C_5 R d^{-3}d_f^{-3}$. Disjoint terms commute.
* Write $s=\sup_i\sum_{f\ni i}\|S_f\|=O(R^{-3})$. Likewise $\sup_i\sum_{f\ni i}d_f^{-3}\le 2\zeta(3)R^{-3}$. The sum of term norms in $[A,S]$ is $O(NR^{-3})$ with support on at most two sites per term. In $[W,S]$ it is $O(NR^{-5})$ with at most three sites per term, by summing the preceding pair estimate over overlapping f. For any family of bounded terms $X_U$ on sets of size at most k,

$$
\sum_U\sum_{f\cap U\ne\varnothing}\|[X_U,S_f]\|
\le 2ks\sum_U\|X_U\|.
$$

Each new support adds at most one site. Thus the fourth nested commutator of A has norm $O(NR^{-12})$, and the third of W has norm $O(NR^{-11})$. Taylor's integral remainder for $\langle e^{tS}G,H e^{tS}G\rangle$ from 0 to 1 uses only these norms divided by the corresponding factorials, since the exponentials are unitary. The expansion through cubic order in S for A and quadratic order for W is uniform even when $N/R^3$ is large.

## Which terms survive

$SG$ is the negative sum of single pair replacements by $v_{ij}$. In $S^2G$ the only components are a multiple of G and replacements on two disjoint pairs. A second pair sharing exactly one excited site annihilates the first replacement by angular orthogonality on the shared or the untouched site. The atomic part preserves angular degrees at every site. Its only surviving contribution through cubic order is $\langle SG,A SG\rangle$. It gives $\sum_{i<j,p}a_{2p}d^{-2p}$ up to $O(Ne^{-cR})$.

A W term with a base diagonal on one of its sites vanishes on integrating that site. For instance averaging over x with density $|g(x)|^2$ replaces $F(de+y-x)$ by $F(de+y)$ and $F(de-x)$ by $F(de)$ by the mean-value property, since the singularities lie outside the support ball. This gives $\langle G,W G\rangle=\langle G,W S^2G\rangle=0$. The linear term $2\Re\langle G,W SG\rangle$ is minus twice the preceding atomic contribution up to exponential errors. The interaction must act on both excited sites to return them to their ground angular channels. Indeed the Taylor expansion converges on $|x|+|y|\le d/2$, and each bidegree projects only onto the same pair of angular degrees. This also eliminates higher Taylor terms without any formal infinite-series interchange outside the support.

In $\langle SG,W SG\rangle$ the two excited pairs must coincide or share a site. In the shared case W has to join the two other sites. Expand W through $d^{-4}$ using the quadratic and cubic terms. The remainder is bounded by $C_6 (|x|+|y|)^4 d^{-5}$ on the balls by Taylor's theorem. All required polynomial moments exist uniformly. A term of total inverse degree 10 vanishes by simultaneous inversion of all local coordinates, since the parity of a factor of inverse degree p is $(-1)^{p-1}$. Terms of degree 11 and above cost $O(NR^{-11})$ in all. For the shared triples, strip the two extra powers of R and sum $\sum_{i<j<k}(d_{ij}d_{ik}d_{jk})^{-3}=O(NR^{-9})$. For coincident pairs the sum is bounded by $O(NR^{-11})$ directly. At degree 9 the coincident contribution vanishes by inversion of just one site.

For the remaining shared term, put $w_a=x_a\phi$ for the three Cartesian directions. These are orthonormal since the angular mean of $x_a^2$ is $r^2/3$ and the radial second moment is 3. Define

$$
z_a=(I\otimes\langle w_a|)K^{-1}(w_a\otimes w_a),\qquad
b_9=36\|z_1\|^2.
$$

Projection onto a different direction on the second site is zero by angular orthogonality. All three $z_a$ have the same norm by rotation. For a fixed choice of shared site, integrating the two outer sites against the dipole interaction gives $\sum_a J_{aa}^3\|z_a\|^2=-6\|z_1\|^2$ up to exponentially small cutoff errors. Exchange of the two atomic coordinates preserves the dipole response, so any of the three sites can be shared. Counting both bra and ket orders gives six contributions per triple. This proves the **negative** energy term $-b_9 T(N)R^{-9}$, hence its positive sign in the binding bound.

## Arithmetic replay

Run the following in this folder with Python 3.10+ and assertions enabled.

```sh
python3 higher.py
python3 audit_higher.py
python3 audit_cluster.py
```

The [main check](higher.py) uses the previous [radial code](response.py). For l+m=4 the squared angular mean at unit radii is
$7!!\,4!/[l!m!(2l+1)!!(2m+1)!!]$.
Indeed the fourth derivative tensor is trace-free and its squared norm is $7!!\,4!$ by contracting its solid Legendre polynomial with itself on a sphere. Explicitly, contraction with four copies of a unit vector of polar angle θ gives $4! P_4(\cos\theta)$. Its squared spherical mean is $(4!)^2/9$, also equal to $4!/9!!$ times the tensor squared norm by the eighth sphere moment. In the angular average on each site only cross-pairings survive the trace-free condition. The means for (1,3), (2,2), (3,1) are $4/3,14/5,4/3$. The existing radial checker uses factor 2 for both new channel types. Hence combine its (1,3) and (2,2) outputs with multipliers $4/3$ and $7/5$, respectively.

For the single Cartesian dipole response, use the same 32×32 proposed radial polynomial as for $a_6$. If the checked endpoints before rounding are a and b, the squared residual in this one direction is $(b-a)/8$, using the angular ratio 1/6 and the gap correction 4/3. The squared solution error is therefore at most $2(b-a)/9$. Partial contraction with the unit dipole cannot increase the norm. In the radial measure $(4/3)r^4e^{-2r}dr$ the first two $L_i^3(2r)$ have means 1 and −1, all others zero. Contracting the second site subtracts the second column of the polynomial from its first. The norm of this contraction uses the tridiagonal Gram matrix from the earlier Laguerre recurrence. For approximate squared norm m and norm error at most δ, the error in m is at most $\delta(2\sqrt m+\delta)$. Upper square roots use integer square roots with upward rounding.

The [replay](audit_higher.py) expands the degree-four solid harmonic directly, integrates the three squared bidegrees by sphere moments, evaluates the response residuals with ordinary monomials, and contracts the dipole polynomial with factorial moments. The same candidate polynomials are used by both methods. All interval tests use exact rationals.

The [standalone cluster audit](audit_cluster.py) tests the triple sign and multiplicity using exact fractions. Each atom has a zero-energy ground state and three excited directions of energy 1/2. A real unit dipole interchanges the ground state and its direction, annihilating the others. With the same J and pair excitation cost 1, the script expands the exponential on 2, 4 and 6 sites, including simultaneous disjoint excitations. For $t=R^{-3}$ it verifies zero norm drift through fourth order and energy $-6S_6(N)t^2-36T(N)t^3+O(t^4)$. This checks the counting only. The continuum estimate uses the operator argument above.

Finally $T(N)/N$ tends by dominated convergence to $\tau=\sum_{h,k\ge1}[hk(h+k)]^{-3}$. Sum the 256×256 square by rounding each summand down in units of $10^{-24}$. Add one rounding unit per term and bound the exterior by $2\zeta(3)\sum_{h>256}h^{-6}\le 1/(2\cdot256^5)$, using $\zeta(3)\le5/4$.
