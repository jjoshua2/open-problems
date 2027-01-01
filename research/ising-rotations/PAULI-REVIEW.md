# Independent Pauli contraction and ground-space overlap bound

All 18 open squares pass. The certified relative width $(U-L)/(-U)$ is at most **0.922754%** at the tabulated fields, with the largest value on 121 sites at $h=2.9$. Every fully separable state has **at least 12.9063% of its weight outside the ground space** on each of the 18 instances. The strongest guarantee in this calculation is **74.7344%** on 441 sites at $h=3.5$. These are lower bounds on excluded weight, rounded down. They require neither ground-state uniqueness nor a spectral gap.

## Independent contraction

[pauli_review.py](pauli_review.py) reads the [archived evidence](../certified-TFI18-open-fixed-product-uppers/RESULT.md) and verifies the source manifest, the 18 official JSON byte counts and SHA-256 and Git blob identities, literal fields, open boundaries, both fixed product controls, and the active total and per-site lower entries. It enumerates all unordered pairs at Manhattan distance one, ordered lexicographically before orienting the edges by checkerboard color. For $M$ edges and $N$ sites the Hamiltonian is

$$
H=-\sum_{ij\in\mathcal E} Z_iZ_j-h\sum_i X_i.
$$

The review evaluates the supplied [integer angles and weights](witness.json) directly without calling the search or amplitude code. Write a real Pauli monomial as $P=X^x Z^z$ with binary masks. For a gate $R=\exp(iu Z_cY_t/2)$, its adjoint action fixes $P$ if $x_c+x_t+z_t$ is even. Otherwise

$$
R^\dagger P R=P\cos u+iP Z_cY_t\sin u.
$$

The second monomial flips $x_t,z_t,z_c$ with sign $-(-1)^{z_t}$. For $\tan(u/2)=k/D$, $D=10^4$, the common denominator is $D^2+k^2$ and the cosine and sine numerators are $D^2-k^2$ and $2Dk$. The checker combines terms with integer arithmetic.

Assign each $ZZ$ term to its even endpoint. Propagate each site's assigned sum backwards through the second layer, then the first. In either layer the gates commute with each other. Gates commuting with the starting observable of that layer can be applied first in the adjoint action and omitted. In particular, the odd neighbors' $Z$ operators commute with the second layer's odd controls. After the final gate touching a site, the expectation of $I,X,Z,XZ$ on its prepared state is respectively $1,\cos t,\sin t,0$, with $t$ the initial rotation angle. This permits exact local contraction. A separate propagation of $-\sum_i X_i$ gives the field slope of the frozen witness.

Controls on $2\times2$ and $3\times3$ open graphs compare exact energies and slopes with a full integer state vector, covering signed inhomogeneous gates, each layer separately and zero initial angles. Both product controls are also checked on each small graph. All controls passed.

## From separable energy to ground-space weight

Let $F$ be the reported lower bound on fully separable energy, $U$ the certified upper bound on ground energy $E_0$, and $G=F-U>0$. Here $F$ is rounded down and $U$ up to multiples of $10^{-10}$ in total energy. The review checks $L<\langle H\rangle\le U<F\le U_{\rm fixed}<0$ and every reported result column exactly.

First consider a product state of energy $E=F+y$. Write $z_i=\langle Z_i\rangle$, $s_i=\sqrt{1-z_i^2}$, and let $d_i$ denote the degree. For the supplied positive integer weights $m_i$, set

$$
r_i=\sum_{j\sim i}m_j/m_i,\qquad u_i=\min(1,h/r_i).
$$

On each edge $2z_i z_j\le(m_j/m_i)z_i^2+(m_i/m_j)z_j^2$. Together with $\langle X_i\rangle\le s_i$, this gives

$$
E\ge-\sum_i \big[h s_i+r_i(1-s_i^2)/2\big].
$$

Each bracket is maximized at $u_i$. Completing the square, including the endpoint case $u_i=1$, gives both the certified floor and the slack estimate
$y\ge\sum_i r_i(s_i-u_i)^2/2\ge0$.

Put $A_i=-hX_i-(\sum_{j\sim i}z_j)Z_i$. Centering every $Z_i$ expresses $H-E$ as a sum of centered $A_i$ and the pair terms $-(Z_i-z_i)(Z_j-z_j)$. Distinct summands have zero cross expectation because at least one site contributes a single centered factor in the product state. Thus

$$
\mathrm{Var}(H)=\sum_i\mathrm{Var}(A_i)+\sum_{ij\in\mathcal E}s_i^2s_j^2.
$$

With the opposite color fixed, minimizing all local fields on one color lowers the product energy by $\sum_{i\text{ in color}}(\|A_i\|+\langle A_i\rangle)$. This is at most $y$ for either color. Since $A_i^2=\|A_i\|^2 I$ and $\|A_i\|\le R_0=\sqrt{16+h^2}$, each local variance is $(\|A_i\|-\langle A_i\rangle)(\|A_i\|+\langle A_i\rangle)\le 2R_0(\|A_i\|+\langle A_i\rangle)$. The sum is at most $4R_0y$.

**Edge count.** The pair sum is at most $M$. The exact test $4(16+h^2)G^2\le M^2$ therefore implies
$\mathrm{Var}(H)\le M(1+y/G)^2$.

**Local refinement.** Bound the pair sum by $\sum_i d_i s_i^4/2$. For $u_i=1$ use $s_i^4\le1$. Otherwise use

$$
s^4=u^4+4u^3(s-u)+(s^2+2su+3u^2)(s-u)^2,
$$

with $s\le1$. Weighted Cauchy–Schwarz on the linear terms and the slack estimate on the quadratic terms yield $\mathrm{Var}(H)\le V+\sqrt{By}+Cy$, where

$$
V=\sum_i d_i u_i^4/2,\quad
B=\sum_{u_i<1}\frac{8d_i^2u_i^6}{r_i},\quad
C=4R+\max_{u_i<1}\frac{d_i(1+2u_i+3u_i^2)}{r_i}.
$$

An empty maximum is zero. The checker takes $R=(1+\lfloor1000R_0\rfloor)/1000$. For any $K\ge V$ with $b=2K/G-C\ge0$ and $4(K-V)b\ge B$, the inequality $\sqrt{By}\le K-V+by$ gives $\mathrm{Var}(H)\le K(1+y/G)^2$. The checker takes the least admissible positive integer below $M$, falling back to the edge count $K=M$ only on the 441-site $h=3.5$ row.

**Projection.** If $f$ is the state's weight on the ground-space projector, Cauchy–Schwarz applied on its complement gives

$$
(E-E_0)^2\le(1-f)\big[\mathrm{Var}(H)+(E-E_0)^2\big].
$$

Since $E-E_0\ge G+y$, this proves
$1-f\ge G^2/(K+G^2)$. The same bound holds for every fully separable mixture by linearity of the projector weight. [pauli_review.csv](pauli_review.csv) reports both the edge-count and refined exclusions as exact fractions. These statements exclude full separability. They do not determine entanglement depth or entanglement across any specified cut.

## Intervals between fields

The true ground energy and minimum fully separable energy are concave in $h$ as infima of affine functions. Linear interpolation of the respective certified lower endpoints therefore gives valid lower bounds. For the upper bound take the smaller of the two adjacent witnesses' affine energies. The review uses exact energies and slopes before display rounding. On either side of their intersection the separation is affine and the relative width is a ratio of affine functions with a positive denominator. Testing both endpoints and the intersection proves the [13 interval rows](bands.csv), including their outward rounding.

| Square | Field interval | Maximum relative width | Minimum separable gap per site | Minimum weight outside ground space |
|---|---|---|---|---|
| 11 × 11 | [2, 3.2] | 1.25602159% | 0.0081298925 | 0.4379% |
| 21 × 21 | [2, 3.5] | 1.03358741% | 0.0041010708 | 0.3878% |

For the last column use the edge count with $G$ set to the uniform total gap, the per-site column times $N$. The same variance argument applies with the interpolated separable floor, since joint minimization on either color needs only a valid floor. The checker uses each band's right endpoint to bound $R_0$. The interval bounds use the same finite graphs and infer no thermodynamic limit.

## Replay and provenance

Run the following from this directory using Python 3.10 or newer and the standard library. The input index must contain the archived product evidence and the same 18 lower endpoints. If a later registry changes these endpoints, pass the checkout at the reservation revision with `--index`.

```sh
python3 -B pauli_review.py > /tmp/tfi-pauli.csv
cmp pauli_review.csv /tmp/tfi-pauli.csv
```

The exact energy, separable bound before rounding and exact slope fingerprints use SHA-256 of ASCII signed lowercase hexadecimal numerator, slash and positive hexadecimal denominator in reduced form. The displayed slope rounds down to a multiple of $10^{-10}$. The independent implementation and the amplitude contraction agree on all three exact fingerprints and all $K$ values.

The coordinator's preclaim index was `2e14c342204fed7ac4148255093b8c90c0fb073c`. The review used the [reservation](../../claims/X-spin-chains-tfi-and-local-phonons.md) at `1a76a8afc45e739ef73ce92b083c08f92e28f5ef`, with lower ledger blob `75e7d67a48e442b6d6acbee36d7c83c2dd1d1c4e`. The archived instance revision was `05ae8fd7ab5a4e4baf336d4f658590397ecec1fc`. The research pin `70050a3a` was checked and unused. The final full review exited zero on one CPU with Python 3.12.16, 9.77 seconds wall, 9.77 CPU seconds and 20,656 KiB peak RSS. No sampler, seed, reference energy or upstream submission was involved.
