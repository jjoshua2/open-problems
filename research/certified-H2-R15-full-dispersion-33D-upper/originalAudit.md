# Independent replay of the finite hydrogen chain bounds

The independent calculation reproduced all ten full bounds, all ten dipole-only bounds and all ten exchange allowances in [bounds.csv](bounds.csv), including the rounding to integer femtohartree. Run `python3 audit.py bounds.csv` in this directory. The only calculation input read from the table is the pair of integers (R,N), checked against the full grid. The script uses exact fractions and does not import the original proof code.

| Atoms | Total binding lower bound at 10 bohr (µHa) | At 15 bohr (µHa) |
|---:|---:|---:|
| 2 | 7.659107019 | 0.614854931 |
| 4 | 23.204666509 | 1.863780157 |
| 6 | 38.749565458 | 3.113818881 |
| 8 | 54.270099674 | 4.363920506 |
| 10 | 69.752088067 | 5.614028940 |

Binding here is $-N/2-E_0$ for the neutral open chain with fixed proton positions and equal spin populations. All energies include proton repulsion. These are variational inequalities for the continuum Hamiltonian. Neither competing fragmentation thresholds nor the exact ground energy follows from them. The comparison values in the prior column match the [earlier table](https://github.com/jjoshua2/open-problems/blob/aaa7a053ae7fd2d29294c77ce70920a92644d5b4/research/hchain-spin-support/README.md), taking the R10 prior and the R15 compact trial. Their proofs are separate.

## Independent calculation of the direct terms

The radial moments are $(s+2)!/2^{s+1}$ under the squared hydrogen 1s orbital. Acting on a solid harmonic of degree $l$ times $r^j$ after factoring out the 1s, the shifted atomic operator replaces $r^j$ by

$$
(l+j)r^{j-1}-j(j+2l+1)r^{j-2}/2.
$$

Angular orthogonality makes both atomic matrices diagonal in the chosen basis. I traced out spectator sites for each pair before contracting the pair operator. This avoids identifying cases by how many orbital labels differ.

For each orbital product I extracted monomial moments from the expansion of

$$
\frac{8(2+t)}{(4+k^2+4t+t^2-2w\cdot u-u^2)^2},\qquad w=ik .
$$

Here $u$ generates Cartesian powers and $-t$ generates radial powers. The neutral charge is its zero-momentum value minus the product transform. This subtracts the electron cloud from the nuclear point charge with the appropriate overlap. For pair displacement $d\hat z$, the left transform takes $-k$ and the right takes $k$. The sign matters for dipole–quadrupole terms.

I averaged transverse powers over azimuth first, then used $w_x^2+w_y^2=4-(k^2+4)-w_z^2$. Every remaining term is an axial derivative of the inverse transform of $4\pi/[k^2(k^2+4)^n]$. Angular integration and the residues of $e^{ikd}/[k(k^2+4)^n]$ at zero (half residue) and $2i$ give, for $d>0$,

$$
F_n(d)=\frac{4^{-n}}{d}
-e^{-2d}\sum_{a+b+c=n-1}
\frac{\binom{n+c-1}{c}d^{a-1}}{a!\,2^b4^{n+c}}.
$$

For $n=0$ the sum is empty. Axial derivatives follow by Leibniz's rule. This derivation retains every exponential tail. A separate comparison against the original pair integrals matched both rational coefficients for each of the 28 by 28 ordered pairs of local orbital products at 10, 15 and 80 bohr (2,352 checks).

## Exchange and sign checks

Projecting the alternating spin assignment onto antisymmetric spatial functions within each spin species is valid at fixed spin populations. The Hamiltonian commutes with that projection. One can expand the projector on one side of both quadratic forms, cancelling its normalization. A nonidentity permutation must move a site to another at least $2R$ away. There is no opposite-spin exchange term. Positivity of the projected norm is checked below. The uncut polynomials times exponentials are in the Coulomb form domain and the atomic action has no interface term.

Write $h=r+r^2/4$, $g=r^2$. The dipole vector has length $h$ and the quadrupole vector has length at most $g$ since $|q|^2/r^4=(5v^2-2v+1)/4\le1$ for $v=z^2/r^2$. For each pair the absolute polynomial correction is bounded by

$$
A d^{-3}(h_i^2+h_j^2)+B d^{-4}(h_i^2+h_j^2+(g_i^2+g_j^2)/4).
$$

Summing gives the envelope $\prod_i F(r_i)$ where $F=1+a h^2+b g^2$, $a=5A/(2R^3)+20B/(9R^4)$ and $b=5B/(9R^4)$. The sum of reciprocal cubes is at most $5/4$, and that of fourth powers at most $10/9$, by retaining the first two terms and integrating the tail.

The shifted atomic action gives vector lengths $(1+r)/2$ and at most $2r$ for dipoles and quadrupoles respectively. For the dipole term use $(1+r)/2\le1+h$. With the operator norm of the dipole tensor equal to 2, the acted pair is bounded by $2A d^{-3}[1+3(h_i^2+h_j^2)/2]$. For the mixed term use the sharper $(1+r)/2\le(1+h)/2$ and $g\le h^2$. After factoring out $B/d^4$, the bound is

$$
(g_i+g_j+h_i g_j+h_j g_i)/2+4h_i h_j
\le 3(h_i^2+h_j^2)+(g_i^2+g_j^2)/8 .
$$

The sum of the constant terms is at most one on the grid. This verifies the factor 3 multiplying the product envelope for the shifted atomic operator.

For two displaced envelopes change variables to $r=u/2+dy$ and $r'=u/2+d(1-y)$ with $0\le y\le1$ and $u\ge0$. Their integrated product is

$$
J(d)=2e^{-d}\int_0^\infty e^{-u}\int_0^1 rr' F(r)F(r')\,dy\,du .
$$

All moments reduce to beta integrals and factorials, including the coincident-center limit. For $d>0$, the product density is at most $e^{-d}F(d)^2/\pi$ because $r+r'\ge d\ge20$ and $e^{-s}F(s)^2$ decreases for $s\ge8$ by degree. At $d=0$ the same bound follows from $F(r)\le e^r$. Splitting the Coulomb convolution at radius $1/2$ gives at most $2J(d)+e^{-d}F(d)^2/2$ uniformly in the test point. For electron repulsion integrate one electron with this bound while holding the other fixed. The other two cross terms are nuclear attractions and the proton pair contributes at most $1/R$.

Ryser inclusion–exclusion yields the permanent of the same-spin overlap bounds. Its square minus $J(0)^N$ counts only nonidentity permutations. The subtraction is exact because the diagonal overlaps are exact. Calling that mass bound $M$ and the maximum Coulomb-to-overlap allowance $C$, the shifted numerator allowance is $M[3+\binom N2(3C+1/R)]$.

The replay raises the odd and even Taylor bounds of degrees 33 and 32 for $e^{-1}$ to integer powers. The direct numerator uses the endpoint selected by each coefficient's sign. The exchange estimates use upper endpoints. In both trials on every row the direct norm exceeds $M$ and the corrected shifted numerator is negative. Division by the direct norm **plus** $M$ therefore gives a valid upper bound. Only the final total energy is rounded upward.
