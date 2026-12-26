# The largest prediction miss is a change of symmetry

This is a finite 4×3 torus at six electrons, hopping t = 1 and diagonal hopping t′ = −0.3 in both diagonal directions. Use the 3 up, 3 down sector and on-site repulsion U ≥ 0. The ordinary kinetic gap at the filling edge is .4. The [error forecast](GAP.md) assigns zero initial tied-shell gain. It predicts a two-step error of .00986 per site at U = 13. The measured error is .05034. A different initial spin state solves this example.

The [all-U proof](CROSSINGS.md) establishes the complete ground-spin sequence 0 → 2 → 3 and narrows both crossings to intervals of width $10^{-14}$. The first certificates below are inputs to that proof.

## The exact competing state

Set x = 0,…,3 and y = 0,…,2. Take the following six real orbital columns with their one-electron eigenvalues.

| Columns | Eigenvalues |
|---|---:|
| Constant | −2.8 |
| cos(πx/2), sin(πx/2) | −2 each |
| (2, −1, −1) and (0, 1, −1) indexed by y | −1.6 each |
| (−1)ˣ | −1.2 |

Fill all six once with parallel spins, then apply the total spin lowering operator three times. Equivalently, evaluate the 6×6 orbital determinant with rows at the sorted up sites followed by the sorted down sites. A doubly occupied site repeats a row and gives zero. The interaction thus annihilates this state. The hopping preserves its total spin S = 3 and contributes the sum of the six one-particle eigenvalues.

$$
E_{\rm F}=-11.2=-56/5,\qquad E_{\rm F}/12=-14/15 .
$$

This is an eigenvalue for **every** U. In [ferro.py](ferro.py) the 48,400 components can be scaled to integers in {−1,0,1}. The squared norm is 8,640. The script verifies $10T f=-112 f$ and $D f=0$ as integer identities. An explicit state alone gives an upper bound on the ground energy.

## What isolates it from the starting state

Use four commuting symmetries in the order translation by two x sites, reflection x → −x, reflection y → −y and exchange of the two sorted spin lists. Spatial operations include both permutation signs. List exchange is represented by matrix transpose in the product basis. The closed-shell restricted product has signs ++++ because each same-spin spatial sign appears twice. The doublon multiplier and all powers of H preserve those signs. The saturated state is in +---. No number of ordinary Krylov iterations from the restricted parent can reach it.

The [block calculation](blocks.csv) uses the 16 sign combinations. Each basis column has one signed entry per member of a configuration orbit. For a representative, omit the column if a stabilizer has incompatible sign. Otherwise entries follow from the signs of the generators and the chosen character. The columns within a block have disjoint supports. Across blocks they are orthogonal by symmetry. The dimensions sum to 48,400. The integer hopping and interaction commute with all four generators.

| U | Lowest in ++++ | Lowest in +--+ | Lowest in +--- | Global minimum |
|---:|---:|---:|---:|---:|
| 3 | −12.110880 | −11.915056 | −11.637210 | −12.110880 |
| 7 | −11.255391 | −11.425624 | −11.200000 | −11.425624 |
| 13 | −10.715168 | −11.155381 | −11.200000 | −11.200000 |

These are numerical **total** energies. At U = 7 the missed symmetry accounts for about .01419 of the .02021 error per site. At U = 13 it accounts for .04040 of .05034. [Tracking two block minima](ferro_locate.py) places the ++++ versus +--+ crossing near U = 4.80578755 and the +--+ crossing with the saturated state near U = 11.51494703. That numerical calculation compares two blocks for the early crossing. The [subsequent proof](CROSSINGS.md) checks all 16.

This is a finite-size example with a particular diagonal hopping and filling. It supports testing competing spin sectors even at a nonzero free gap. It does not imply the same order on the two large stripe cells or a thermodynamic phase transition.

## A computer-assisted bound on saturation

Define $U_*$ as the smallest repulsion at which the spin-3 eigenstate is a ground state. In units of t,

$$
\boxed{\frac{6037148}{524288}<U_*<\frac{6037149}{524288}} .
$$

The interval is approximately (11.514945984, 11.514947891), with width $2^{-19}$. Above it the ground energy per site is exactly −14/15. Uniqueness here means one vector up to scale in the balanced sector. Spin rotations supply the rest of the multiplet in the full six-particle space. Every six-particle spin multiplet contains a balanced member, so this restriction preserves the energy minimum.

**Lower endpoint.** The [integer trial coordinates](ferro_negative.csv) in block +--+ give a strictly negative quadratic form for $10q[H(p/q)+11.2I]$, with $q=524288$ and $p=6037148$. Its value is −3366924828098915136. The state of energy −11.2 therefore cannot be a ground state at that point.

**Upper endpoint.** For each symmetry basis B test $B^T[10H(p/q)+112I]B$ with $p=6037149$. In the block containing the exact kernel vector $f=Bz$, add $zz^T$. Every resulting matrix is positive definite. In the exceptional block this proves strict positivity on the coordinate hyperplane orthogonal to z. Since the unmodified form kills z, the original matrix is positive semidefinite with exactly that kernel. All other blocks are positive definite. The strict gap to the complement persists in an open neighborhood. Finally D is positive semidefinite and kills f, so once saturation occurs no higher U can reverse it. These facts justify both strict endpoints.

### Certifying the spin at 3 and 7

Exactly one eigenvalue in the balanced sector lies below −12 at U = 3. It has S = 0. Exactly one lies below −11.3 at U = 7. It has S = 2. These statements concern the ground-state labels and separating thresholds. The remaining digits of the block energies in the table come from numerical eigensolves.

1. Use [integer witnesses at 3](spin_negative_3.csv) and [at 7](spin_negative_7.csv) to show that at least one direction lies below each threshold. The quadratic forms multiplied by ten are −20453666667690301008 and −23173479546060683608, respectively.
2. Test every block at the same threshold with a single rank-one addition in the target block. Use $qq^T$ with q proportional to $B^Tp$ for a vector p of known spin in that block. At 3 use the closed-shell determinant product in ++++. At 7 fill five up orbitals and one down orbital, then apply total spin lowering twice to reach +--+. The shared spatial orbital is the lowest one. The [spin checker](ferro_spins.py) verifies the integer relation $S^-S^+p=S(S+1)p$ at zero spin projection.
3. Positive definiteness after the addition implies that the original form is strictly positive on the codimension-one hyperplane orthogonal to p. Thus there can be at most one eigenvalue below the threshold, and its eigenvector has nonzero overlap with p. The spin-independent Hamiltonian commutes with total spin. Its unique eigenvector below threshold must therefore have the same spin as p.

### What is checked exactly

A floating-point factorization only proposes a lower-triangular integer matrix Q. The decisive check is

$$
R=2^{2b} A-QQ^T,\qquad R_{ii}>\sum_{j\ne i}|R_{ij}|
$$

for the matrix A under test, including any pin. Here b = 39 for the saturation bound and b = 19 for the spin tests. All entries of A are dyadic with denominator dividing $2^{19}$. The strict diagonal inequalities make R positive definite and hence A positive definite. Cholesky pivot accuracy and convergence of the eigensolver do not enter this implication. The approximate factors can vary across machines, so the recorded positive margins can also vary.

* [First pass](ferro_cert.py) splits Q into two integer parts for the fine test. It bounds each row's squared norm in each part below $2^{52}$ so ordinary binary64 dot products of the integer parts, including the symmetric cross terms, stay in the exact integer range. It checks the residual with scaled integer arithmetic. [Saturation margins](ferro_positive.csv) · [spin margins](spin_positive.csv) · [saturation log](ferro-cert.log) · [spin log](ferro-spins.log).
* [Second pass](independent.py) rebuilds hopping by removing, appending and sorting orbitals. It compares every hopping and every double occupancy, uses the same symmetry decomposition, verifies the negative witnesses with Python integers and recomputes all 48 positivity tests. The [C++ checker](integer_gram.cpp) multiplies the full integer Q directly with signed 128-bit accumulation. Each factor entry has magnitude below $2^{46}$, n is at most 3,200 and each scaled matrix entry has magnitude below $2^{34}$ before the dyadic rescaling. Absolute row sums fit within 117 bits. [Integer margins](integer_margins.csv) · [log](independent.log). This is a second implementation of the hopping and positivity checks in the same study.
* The CSVs record the margins and the short negative witnesses. The large triangular factors are regenerated at replay. One initial check of the ferromagnetic vector assigned coefficients from representatives before projecting into a character. It correctly failed. The final decomposition uses $(B^Tf)_i/(B^TB)_{ii}$, checks reconstruction in the unique nonzero block, and checks orthogonality to f everywhere else.

### The repair

For U = 7 the S = 2 determinant with optimized doublon weight followed by two Krylov steps gives −11.36837723 total, against −11.18312421 for the original product. The error per site drops from .0202083 to .0047705. Six steps from S = 2 give −11.42507276, error .00004591 per site. At U = 13 take the saturated determinant itself. [Spin trial data](spin_repair.csv) · [transfer to 273 cases](SPIN_SCAN.md).

### Replay the certificate

Run from a clean copy of this folder next to the [shell code](../hubbard-shell-sectors/). Use Python with assertions enabled, NumPy, SciPy and g++ with OpenMP and signed 128-bit integer support. None of these commands invokes the leaderboard scorer. The full replay is CPU intensive.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3
python3 ferro.py
python3 ferro_locate.py
python3 spin_repair.py
python3 ferro_cert.py
python3 ferro_spins.py
g++ -O3 -march=native -fopenmp -shared -fPIC -std=c++17 integer_gram.cpp -o integer_gram.so
python3 independent.py
~~~

For the direct integer replay alone, compile the checker and run the last command using the archived negative witnesses. Keep the original witness CSVs if comparing their exact quadratic-form values. A different eigensolver may return a different valid negative vector.
