# Independent Holstein audit and refinements

This analysis covers the canonical spinless chain at limiting density $1/2$, $t=\omega=1$, with $+g n_i(b_i^\dagger+b_i)$ and no zero point. The energy unit is $t$ per site. Write $e_0$ for unrestricted energy, $e_{\rm sep}$ for the infimum over trace-closed mixtures of electronic and phonon product states, and $D=e_{\rm sep}-e_0$. Each factor can have arbitrary internal correlations.

The original comparison and commutator argument pass. A separate check of a new integer state gives $D(1.5)\ge0.074738441027$ with a 1,024-site block and $D(1.5)\ge0.075033661091$ with a 32,768-site block. The latter bound combines with a two-site calculation and concavity in the squared coupling to confine **every maximizer on $g\ge0$ to $(0.69,1.94)$**. This does not locate a unique maximum or imply monotonicity between the sample points.

- [Independent integer transfer calculation](TRIAL.md) checks the new trial, including a direct two-site cross-check.
- [Peak bracket](PEAK.md) proves the additional concavity and interpolation steps. The larger trial block is used here.
- [Strong-coupling expansion](ASYMPTOTICS.md) proposes a separate analytic derivation of $D(g)=1/(4g^4)+O(g^{-6})$. Its last section also gives a short trial proof that the cost is positive at every finite nonzero coupling. No threshold or peak bound here relies on the expansion.

The new derivations in this directory are distinct from the archived evidence. Their independent review status should be reported separately from the prior registry reviews. Run the following from this directory with standard Python 3.10 or newer, with assertions enabled.

~~~sh
python3 independent.py
python3 check.py
~~~

The first script uses the sibling file [trial6.json](../holstein/trial6.json). The second checks the endpoint arithmetic and the Jacobi and peak certificates below. It takes the prior endpoint decimals and the indicated output of the first script as inputs. The mathematical arguments, including the continuum and infinite-oscillator steps, still require reading. No stochastic verifier, energy extrapolation, official score or phase identification is used.

## Inputs checked directly

The archived inputs below are pinned at research-index revision e79ab95bf56b428bcf84aa237e029fc67bc4adaa. This audit carries their certified intervals forward. It does not rerun every archived lower-bound proof.

- [Physical energy bounds](https://github.com/jjoshua2/open-problems/blob/e79ab95bf56b428bcf84aa237e029fc67bc4adaa/CERTIFIED_THERMODYNAMIC_BOUNDS.md)
- [Separable intervals](https://github.com/jjoshua2/open-problems/blob/e79ab95bf56b428bcf84aa237e029fc67bc4adaa/research/certified-Holstein-TDL-spinless-exact-static-separable-transfer/RESULT.md) and [scalar proof](https://github.com/jjoshua2/open-problems/blob/e79ab95bf56b428bcf84aa237e029fc67bc4adaa/research/certified-Holstein-TDL-spinless-exact-static-separable-transfer/independent/README.md)
- Raw TDL instance blobs in quantum-many-body-leaderboard/quantum-many-body-leaderboard, checked for model, signs, density, coupling, units and extrapolation status. The hashes in ascending order of coupling are babdaff406b59dc07ca50b1ea4516b3afba03e68, 94c59267441136b637d87568c746ee5f707d4f2d and 938fe870ad874f95548662c6b39d46d4c9b716e9.

Subtract the physical upper from the separable lower and the physical lower from the separable upper. These are the **archived** enclosures before the new trial.

| $g$ | $e_{\rm sep}$ | $e_0$ | $D$ |
|---|---|---|---|
| 0.5 | [−0.699219772368, −0.699119772367] | [−0.7484438635, −0.7174376099] | [0.018217837532, 0.049324091133] |
| 1.5 | [−1.336327045060, −1.336327045059] | [−1.466, −1.390043092] | [0.053716046940, 0.129672954941] |
| 2 | [−2.123048302726, −2.123048302725] | [−2.1840572, −2.140975128] | [0.017926825274, 0.061008897275] |

The archived endpoints give $D(1.5)-D(0.5)\ge0.004391955807$. The original strict gate for $D(1.5)>D(2)$ is $U_{1.5}<-1.397335942335$. The proposed rounded gate $-1.397336$ is sufficient. The extrapolated DMRG central values do not enter.

## Forms, separability and limits

At fixed length the oscillator form domain is the domain of the square root of total boson number. Since the electronic $n_i$ are projections, it is also the domain of the sum of completed oscillator squares with $B_i=b_i+g n_i$. The graph norms agree up to finite constants. In particular $H+C\ge N_{\rm ph}/2$ for some finite $C$. All finite-energy states therefore have finite oscillator number expectation. A local projection of the phonon factor onto total number at most $M$ preserves separability after normalization. On each finite-dimensional projected space separability is the ordinary convex hull. Projection converges in the number form norm, by the vanishing energy tail and Cauchy–Schwarz for the linear terms. This argument also applies to density matrices by decomposing their number expectations. Consequently the separable infimum equals the infimum over products of the two factors, including for the trace closure. The electron factor can be restricted to the chosen number sector by the same local-filter argument.

For either class, open-chain energies at exact half filling on even lengths are subadditive under concatenation. A seam hop changes the number in each block, so its expectation vanishes in a product of fixed-number blocks. Completion of squares and the hopping norm give a lower bound linear in length. Subadditivity then gives the limit. For a length $L$ and number $N$ with $N/L\to1/2$, let $d=|L-2N|$. For an upper bound append $d$ occupied or empty sites to a half-filled chain of length $L-d$. For a lower bound append the opposite type to the given chain to get exact half filling on length $L+d$. Occupied sites have oscillator displacement $-g$ and empty sites have vacuum, so the changes are $O_g(d)$ in total and $o(1)$ per site. A signed boundary bond has norm one, hence contributes at most $1/L$ to the change in energy density. This also resolves the odd lengths and the nearly half-filled convention of the original records.

## Commutator audit

Let $K$ denote the positive-sign sum of nearest-neighbor hoppings, allowing real bond signs $s_{ij}=s_{ji}=\pm1$. Define

$$
 J_i=\sum_{j\sim i}s_{ij}(c_i^\dagger c_j-c_j^\dagger c_i),
 \qquad
 [B_i,J_i]=g\sum_{j\sim i}s_{ij}(c_i^\dagger c_j+c_j^\dagger c_i).
$$

Each edge is counted twice when summing the commutators. The signed sum of the neighboring modes divided by the square root of the degree is a normalized CAR mode orthogonal to site $i$. On the joint one-particle sector $J_i$ is the degree square root times a skew rotation and it is zero on the other sectors of these two modes. Thus $\|J_i\|\le\sqrt2$. The bounded electronic operators preserve the form domain. Both products in the commutator exist there, or follow by approximation from finite oscillator vectors.

For a unit vector put $x_i=\|B_i\psi\|^2$ and $x=L^{-1}\sum_i x_i$. Then $\|B_i^\dagger\psi\|^2=x_i+1$. Cauchy–Schwarz applied to the two terms and concavity of square root yield

$$
 \frac{|\langle K\rangle|}{L}\le a(\sqrt{x}+\sqrt{1+x}),\qquad
 a=\frac1{\sqrt2\,g}.
$$

Here $g>0$. The energy per site is $-g^2 N/L+x-\langle K\rangle/L$. A fixed occupation pattern with the corresponding product of displaced oscillator vacua gives the separable upper $-g^2N/L$. Using $\sqrt{1+x}\le1+x/2$ and maximizing over $\sqrt x\ge0$ proves

$$
 0\le D(g)\le a+\frac{a^2}{4-2a}\quad(a<2).
$$

Thus $D(g)\to0$ and $D(g)<0.051162$ for $g\ge14$. No assumption about entanglement entropy is involved.

## Scalar separable estimates

For $q=g^2>0$ the pinned scalar proof gives

$$
 e_{\rm sep}(g)=\min_{y\ge0}\left[-\frac q4+\frac y{4q}
 -\frac12\left\langle \sqrt{y+4\cos^2 k}\right\rangle_k\right],
$$

with normalized uniform momentum average. Briefly, minimizing the phonons gives the electronic kinetic energy minus $q\sum_i p_i^2$, for mean occupations $p_i$. At half filling linearize the centered square with a real diagonal field $V$. The Pauli inequality for $T+V$ gives the lower term $-\operatorname{Tr}|T+V|/2$ after cancellation of $\operatorname{Tr}V/2$, with $T$ the kinetic matrix. Average the square under sublattice conjugation and then translations, applying trace square-root concavity both times. The first step removes the anticommutator and the second replaces $V^2$ by its mean $yI$. A staggered field of magnitude $\sqrt y$ realizes equality on an even ring because the spectrum comes in opposite pairs. The half-filled Slater determinant and the optimized coherent states give attainment. Riemann sums converge uniformly on $0\le y\le q^2$, which contains the minimum by differentiation for $y\ge q^2$.

Jensen's inequality bounds the average by $\sqrt{y+2}$ and yields $e_{\rm sep}\ge-q/2-1/(2q)$ by completing the scalar square. For the opposite direction take $y=q^2-2$ when $q^2\ge2$. Use $u=2\cos(2k)/q^2$, $\langle u\rangle=0$, $\langle u^2\rangle=2/q^4$, and

$$
 \sqrt{1+u}=1+\frac u2-\frac{u^2}{2(1+\sqrt{1+u})^2}.
$$

It follows that

$$
 e_{\rm sep}+q/2\le-\frac1{2q}+\frac{c(q)}{q^3},\qquad
 c(q)=\frac1{2(1+\sqrt{1-2/q^2})^2}.
$$

Here $c(q)\le0.13$ for $g\ge2.8$ and $c(q)\le0.136$ for $g\ge1.94$.

## Two-site bound for the entire strong-coupling interval

Split the completed positive squares equally over the two adjacent bonds of a ring. The resulting bond Hamiltonian is

$$
 h_{ij}=\tfrac12(B_i^\dagger B_i+B_j^\dagger B_j)
 -s_{ij}(c_i^\dagger c_j+c_j^\dagger c_i).
$$

It is nonnegative outside the bond's one-electron sector. Inside that sector the symmetric oscillator can be shifted independently and dropped as a nonnegative term. For the relative oscillator $b$ the rest is $(b+\sqrt{x}\,\sigma_z)^\dagger(b+\sqrt{x}\,\sigma_z)/2-\sigma_x$ after a sign gauge, $x=g^2/2$. The two-site CAR sector can always be ordered first in Fock space, including for a seam bond. The symmetry $\sigma_x(-1)^{b^\dagger b}$ splits the operator into two half-line Jacobi matrices. At level $n\ge0$ their diagonals are $(n+x)/2\pm(-1)^n$ and squared off-diagonals to $n+1$ are $(n+1)x/4$.

To prove $h_{ij}\ge-\delta$, add $\delta$ and split at level 64. The discarded tail is bounded below by $64/4-x/2-1+\delta>0$, using $\|(b+\sqrt{x}\sigma_z)\psi\|^2\ge\|b\psi\|^2/2-x\|\psi\|^2$. Only the link $63\leftrightarrow64$ crosses the split. Completing its square bounds the required subtraction at 63 by the squared link divided by this tail floor. Backward elimination with rational positive pivots proves positivity of the remaining finite form for each sign. Thus the bound retains all oscillator levels.

The bond infimum is nondecreasing in $g\ge0$. Given $g'\ge g$, append a free oscillator per site and rotate the two oscillator coordinates so the displacement vector of norm $g'$ has components $g$ and $\sqrt{g'^2-g^2}$. This writes the enlarged operator as $h_{ij}(g)$ plus a nonnegative square sum. The appended free oscillators have zero ground energy, proving the comparison. Consequently a certificate $-\delta$ at the left endpoint $\ell$ bounds $e_0(g)+g^2/2$ below on all $g\ge\ell$.

For each interval $[\ell,r]$ in the script choose $\delta$ equal to the target plus $1/(2r^2)-0.13/r^6$. This saving is decreasing throughout the range, so the scalar trial at any intermediate $g$ proves $D(g)$ is at most the target. On the last unbounded interval use zero saving. The rational pivots certify

| Range | Upper bound on $D$ |
|---|---|
| $g\ge3.22$ | 0.053700 |
| $g\ge2.8$ | 0.074700 |

The first already beats the archived lower bound at 1.5. The second beats the new 1,024-site lower bound. The [peak bracket](PEAK.md) closes the remaining range down to 1.94 using the larger block.
