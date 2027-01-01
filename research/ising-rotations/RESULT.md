# Open Ising squares below the fully separable energy

All 18 finite Pauli Hamiltonians from [the fixed-product archive](../certified-TFI18-open-fixed-product-uppers/RESULT.md) now have rigorous upper endpoints strictly below the energy of **every** fully separable state. [Results](results.csv) give exact fractions. Each literal open graph satisfies

$$
 L < \langle H\rangle_{\rm circuit} \le U < S \le E_{\rm sep}\le U_{\rm fixed}<0,
 \quad L\le E_0\le U .
$$

Here $E_{\rm sep}$ is the minimum over fully separable density matrices. The verified improvement in U is 0.03112–0.15616 per site, reducing the previous absolute bracket widths by at least 79.23%. The maximum relative width $(U-L)/(-U)$ drops from 6.350311% to **0.922754%** (11×11, h=2.9). The smallest is 0.113415% (21×21, h=2), both displayed outward. The separation $S-U$ ranges from 2.0369806504 to 49.8466062341 in total energy. These are finite variational certificates. No lower endpoint changes, sampling claims, physical phase inference, multipartite depth claim or leaderboard ranking.

## Inputs and trial

Preclaim research-index 2e14c342204fed7ac4148255093b8c90c0fb073c, claims/X-spin-chains-tfi-and-local-phonons.md at 1a76a8afc45e739ef73ce92b083c08f92e28f5ef. Research pin 70050a3a unused. [Source audit](source.py) checks the previous archive SHA-256, all official Git blob identities at 05ae8fd7ab5a4e4baf336d4f658590397ecec1fc, the exact fields and lower bounds, and reconstructs both earlier tilts. Source rows containing estimates play no part. Units are Pauli totals for

$$
 H=-\sum_{ab\in E}Z_aZ_b-h\sum_i X_i ,
$$

with one edge for every horizontal or vertical nearest neighbor, open in both directions. Label sites row-major from zero. A is the even checkerboard (row + column even), B the odd checkerboard. Write $R(t)=\exp(+itY/2)$, with upper right entry $+\sin(t/2)$. Use a product of $R(t_i)|+\rangle$, then all $R_b(p Z_a)$ for $a\in A,b\in B$ adjacent, then all $R_a(q Z_b)$. Each family commutes internally. Gates sharing sites can be scheduled by edge coloring. The real rotations preserve norm.

In [witness.json](witness.json) entries t are in site order, p and q in lexicographic order of sorted endpoint pairs. Each integer n encodes $\tan(\theta/2)=n/10000$. Each p list and each q list is constant within its instance. Hence $(\cos\theta,\sin\theta)=(10^8-n^2,20000n)/(10^8+n^2)$. Search uses at most eight angles, six by degree and color plus p,q. At each odd side length, all corners have the same color, so one fitted angle is unused. The two numerical starts in [propose.py](propose.py) are only a proposal mechanism. All reported inequalities use fresh integer evaluation. The m list gives positive separability weights in units of $10^{-8}$, with arbitrary common scaling.

## Local contraction

[verify.py](verify.py) sums two kinds of local contributions to $-H$. The neighborhood of each root extends only two edges, regardless of system size. The same argument applies to general bipartite graphs of bounded degree, with work linear in the number of sites at fixed degree for fixed-size inputs and local contractions. Only identical labeled neighborhoods are grouped. The formulas below use ordinary complex notation. The replay stores integer real and imaginary parts over common denominators. It also extracts the exact coefficient of h.

**Even root a.** Average over the other A spins touching any neighbor b of a, with independent probabilities $(1+z_i\sin t_i)/2$. Set $\beta_b=t_b+p\sum_{i\sim b,i\ne a}z_i$. Conditional B states after the first layer are $R(\beta_b+pz_a)|+\rangle$. For each choice $z=\pm1$ of the diagonal A element, use mass $M_b=1$ and signed moment $D_b=\sin(\beta_b+pz)$. For the off-diagonal pair label $z=0$, use $M_b=\cos p,D_b=\sin\beta_b$. These follow by multiplying corresponding real B amplitudes of the two branches and taking their sum and difference.

Let $Q=q\sum_{b\sim a} z_b$. Undoing the last rotation sends $X_a+iZ_a$ to $e^{iQ}(X_a+iZ_a)$. Thus the desired $hX_a+\sum_b Z_a Z_b$ is obtained by taking the real part after multiplication by $h-i\sum_b z_b$. To sum the B indices, start $g=1,f=h$ and for each b simultaneously replace

$$
 (g,f)\mapsto (gu,fu+gv),\quad
 u=M_b\cos q+iD_b\sin q,\quad v=M_b\sin q-iD_b\cos q .
$$

The diagonal term contributes $-z(1+z\sin t_a)\operatorname{Im}(f)/2$, and the off-diagonal pair contributes $\cos t_a\operatorname{Re}(f)$. This treats every physical ZZ edge exactly once.

**Odd root b.** Contract $X_b$ by setting its bra spin to + and ket spin to −, and doubling (real amplitudes). Last-layer rotations cancel except at neighbors a. At each such a the surviving matrix is $R(-2q)$. Its diagonal is $\cos q$, with off-diagonal $-z_a\sin q$ for bra spin $z_a$. Choose a subset T of those neighbors to flip between bra and ket and sum over their bra signs. For $a\notin T$ take $z_a$ distributed as in the A calculation. The local contribution before multiplying by h is the sum over T and flipped signs of the expectation over unchanged neighbors of

$$
 \prod_{a\notin T}\cos q\;
 \prod_{a\in T}\frac{-z_a\sin q\cos t_a}{2}\;
 \left[\cos\left(t_b+p\sum_{a\notin T}z_a\right)
       +\sin\left(p\sum_{a\in T}z_a\right)\right]
 \prod_{b'\ne b}\cos\left(p\sum_{a\in T\cap N(b')}z_a\right).
$$

All unqualified a indices range over neighbors of b. The square bracket is twice the product of the + and − amplitudes on b. Each other B site gives a cosine of its half-angle difference. Unchanged signs in the first cosine average by replacing each exponential by $\cos p+i\sin p\sin t_a$. This leaves at most $3^4$ assignments per B root.

## Excluding the whole separable set

For any product state, write $x_i,z_i$ for the local Pauli means, so $x_i^2+z_i^2\le1$. For arbitrary positive m,

$$
 z_i z_j\le\frac12\left(\frac{m_j}{m_i}z_i^2+\frac{m_i}{m_j}z_j^2\right),
 \qquad c_i=\sum_{j\sim i}\frac{m_j}{2m_i}.
$$

The maximum of $h x_i+c_i z_i^2$ is bounded by the maximum of $hx+c_i(1-x^2)$ for $-1\le x\le1$. This is h for $2c_i\le h$, otherwise $c_i+h^2/(4c_i)$. Negating the sum gives the separable floor, also valid for mixtures by linearity. Its weights are rounded from a mean-field iteration, whose convergence is immaterial. The computed S rounds **down** and U rounds **up**, both at $10^{-10}$ total, before forming exact site energies and ratios. The independent review uses product-state variances to show that any separable state has **at least 12.90% weight outside the ground space** on each tested row. For 21×21 at h=3.5 the exclusion is at least 74.73%. These are per-row bounds, distinct from the continuous intervals below. [Cross-checks](bands.py) recompute the integer variance envelopes and compare fingerprints of the unrounded energy, field slope and separable floor with the independent Pauli calculation.

## Fields between the measured values

Both the unrestricted minimum and the separable minimum are concave in h, as minima of affine functions. Interpolate L and S linearly between consecutive tested fields on one graph. They remain valid respective lower bounds. Each fixed trial has slope $-\sum_i\langle X_i\rangle$, so take the smaller of the two exact endpoint trial lines for U. On each segment, S−U is linear and the relative width is a ratio of affine functions with positive denominator. It suffices to test the endpoints and any internal line crossing. [bands.csv](bands.csv) uses exact trial slopes and energies, rounds the guaranteed separation per site down and relative width up to multiples of $10^{-10}$.

| Graph | Entire field interval | Relative width at most | Separation per site at least |
|---|---|---:|---:|
| 11×11 | 2 to 3.2 | 1.25602159% | 0.0081298925 |
| 21×21 | 2 to 3.5 | 1.03358741% | 0.0041010708 |

No new benchmark trials are used between those fields. Shrinking the largest remaining width would call for an additional layer or distance-dependent rotations near the edges, with a fresh independent contraction. The worst measured row is 11×11 at h=2.9, while the widest continuous segment is h=2 to 2.5 on the same square.

## Replay

Use Python 3.12 with the standard library, running in this folder with INDEX set to the preclaim research-index checkout containing the prior product archive. Set PEER_CSV to the independent pauli_review.csv. Omitting that final argument still regenerates the bands.

```sh
python source.py "$INDEX"
python controls.py
python verify.py "$INDEX" > /tmp/tfi18-replay.csv
cmp /tmp/tfi18-replay.csv results.csv
python bands.py "$INDEX" "$PEER_CSV" > /tmp/tfi18-bands.csv
cmp /tmp/tfi18-bands.csv bands.csv
```

[controls.py](controls.py) independently multiplies unnormalized integer gates on all 512 amplitudes of a 3×3 test graph. Both fixed products, one-layer cases, and two signed two-layer cases match the exact slope and total. [timing.log](timing.log) and [bands.log](bands.log) record single-lane author replays. No stochastic precision or error bars apply.

For optional proposal regeneration only, use GCC 14.2, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 in a scratch copy. This writes witness.json. Last-place numerical differences can change rounded proposals, so retain the archived integers for certification. [propose.log](propose.log) records the selected continuous trial, objective calls, lower and old upper per site and timings.

```sh
g++ -std=c++17 -O3 -shared -fPIC search.cpp -o search.so
OPENBLAS_NUM_THREADS=1 python propose.py "$INDEX"
```
