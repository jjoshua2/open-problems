# Floors from the entropy condition

`floor.py` proves a floor on the ground-state energy per site of the spin-1/2 triangular magnet, from marginals on 16 sites. It holds for the infinite lattice and for
QMBL's periodic cells with 64, 100, 108, 144, 196, 300, 324, 400, 576, 900 and 1764 sites.

| Coupling | Data | Proved floor | Before (19 sites, no entropy condition) | Sampled energy |
|---|---|---:|---:|---:|
| J2 = 0 | `c16_J2_0.npz` | -0.56848 | -0.57664 (ours), -0.57140 (Left to Solve 334943) | -0.5514 to -0.5532 |
| J2 = 1/8 | `c16_J2_0.125.npz` | -0.52843 | -0.53498 | -0.507 to -0.513 |

    OPENBLAS_NUM_THREADS=4 python floor.py c16_J2_0.npz            # about 4 minutes, 3 GB
    python floor.py c16_J2_0.npz --cells-only                      # only which cells the argument covers, in seconds

Needs numpy only. The last line starts with `PROVED`. The data files hold T and the operators X_j as whole numbers. L is found again in every run, so the last digits of the floor can differ
between machines; whatever is printed is proved.

## The condition

Average a ground state of a periodic cell over all translations, rotations and reflections. It keeps the ground-state energy, and its density
matrix on a set of sites depends only on the shape of the set. Let C be the 16 sites, c an outer site of C, and B the other 15. If no site of B is the image
of a site of B under the half turn about c, weak monotonicity of the entropy, S(Bc) + S(B'c) >= S(B) + S(B'), gives

    S(rho_C) >= S(rho_B) .

Consistency of the 16-site marginals doesn't imply this. It brings in the 31 sites of B, c and B'.

**It holds exactly on a finite cell**, not only on the infinite lattice. The only thing to check is that the 31 sites stay different when the periods of the cell are
divided out. `fits` does this in integers, together with the symmetry of the cell.

The condition is known. Poulin and Hastings (PRL 106, 080403, 2011) used conditional entropies for lower bounds on the free energy and the ground-state energy, and Fawzi, Fawzi
and Scalet (J. Math. Phys. 65, 032201, 2024) state this form for infinite lattices and compute chains with up to 8 sites. Poulin and Hastings
say that their numbers would be rigorous only if the optimisation were solved exactly. The certificate below removes that restriction. We
have not found it in these papers, but we have not searched the literature beyond them.

## The certificate

K is the Hamiltonian per site written on C: neighbour pairs with weights adding up to 3 (and 3 J2), plus X_j on R_j minus X_j on h_j(R_j) for four overlaps of C with its images,
averaged over the six symmetries of C. For any matrices X_j, tr(K rho_C) = e_0. For any T > 0 and any symmetric L on B

    e_0 >= -T ln lambda_max(Y),   M = tr_c exp(-K/T + <L>),   Y_ij = M_ij (l_i - l_j) / (exp l_i - exp l_j)

in the eigenbasis of L, where <L> is the average of L over the symmetries of C. Proof: K may be replaced by K + T (L - <L>), because L - <L> averages to zero. Then

    tr K rho_C >= tr K rho_C - T S(rho_C) + T S(rho_B) >= -T ln g(rho_B),   g(s) = tr exp(-K/T + ln s),

by the condition and the Gibbs variational principle. g is concave (Lieb 1973) and homogeneous of degree one. So g(rho_B) is at most the derivative of g at exp(L)
applied to rho_B, which is tr(Y rho_B) <= lambda_max(Y).

Nothing about convergence has to be proved: a poor L or X only gives a weaker floor. At the optimum L = ln rho_B, X_j is fixed by equal marginals on R_j and h_j(R_j), and T is where the entropy
condition holds with equality.

## Rounding

All steps are in double precision with bounds on the error. What makes them small is where an error enters:

- Errors before the exponential (K, basis, lifts, eigenvectors of the exponent) change the exponent by at most delta in norm, and tr exp is monotone. They cost a factor
  exp(delta), here 1e-7.
- Errors after it, at most eps in norm (2e-10), are covered by adding eps exp(-l_i) to the diagonal of Y, because the map from M to Y is positive and takes the identity to
  exp(-L). The small eigenvalues of exp(L) must therefore be cut off, here at 1e-6 of the largest.
- The largest eigenvalue is proved by a floating-point Cholesky decomposition with Rump's bound.

As with the 19-site proofs, this is one grade weaker than exact arithmetic. It assumes IEEE doubles and matrix products made of ordinary sums of products.

## How the numbers were found

At the optimum all of these stand still:

    L <- ln rho_B,   X_j <- X_j + a T (ln rho_{R_j} - ln rho_{h_j(R_j)}),   ln T <- ln T - b (S(rho_C) - S(rho_B)).

The search moves them together, in single precision, 30 to 40 rounds of 6 seconds on 4 cores (with `exchange.so`). The code is in `../../search/entropy/`: `search.py`, then `store.py` for the data file.

The iteration for L is slow for one reason: a change of L by a symmetric operator on the inner sites (the sites that no symmetry of C takes to c) nearly reproduces itself. Without quantum
fluctuations it would do so exactly. Anderson acceleration stalls on these many slow directions. The heavy-ball method, L <- L + 2.9 (ln rho_B - L) + 0.5 (L - last L), settles them in
about 20 rounds from almost any start, and a few plain rounds then settle the rest. `floor.py` does this, so it needs no stored L.

| Cluster | Overlaps | J2 = 0 | J2 = 1/8 |
|---|---|---:|---:|
| 7 sites | | -0.60964 | |
| 12 sites | | -0.58082 | |
| 16 sites | 13 and 12 sites | -0.56864 | -0.52869 |
| 16 sites | 13, 12, 11 and 10 sites | -0.56841 | -0.52837 |

(values of the search, before rounding is accounted for)

The corner at c matters more than the number of sites. c should have as much as possible of the half plane beside it filled. A 13-site star, whose tips are sharp, gives only -0.58906,
hardly better than without the condition (-0.58954).

**What did not help** (tested at the 16-site optimum, J2 = 0):

- The general condition S(c|A) + S(c|A') >= 0 for two sets A and A' without a common site. For c the central site and for one of its neighbours, over all ways to put two copies of C on top of each other, the smallest
  sum is 0.03, so the condition is already satisfied. We didn't finish the third kind of inner site.
- The ground-state condition <O'[H, O]> >= 0 for every operator O on the four sites whose neighbours all lie in C. The smallest ratio to <O'O> is 0.95, apart from the identity.
- Overlaps of 8 and 9 sites. They agree to 1e-4 without being asked to.
- A structure factor S(q) >= 0 on the whole lattice. The pair correlations inside C can be continued so that S(q) >= 0.11 at every momentum of a 24 x 24 torus.

## Faster exchanges

`exchange.c` does the innermost loop of `floor.py` in C with several threads. It is optional and gives the same bits as numpy, so the rounding bounds are the same. Without fused
multiply-adds, as the flags demand, the operations are the same ones in the same order:

    gcc -O3 -march=native -ffp-contract=off -fopenmp -shared -fPIC -o exchange.so exchange.c

`floor.py` uses `exchange.so` if it finds it beside itself.

## 18 sites and the corrected rounding budget

An audit found that `floor.py` takes a maximum of two rounding errors where their sum is needed. `corrected.py` replaces every step that carries a rounding bound. The corrections are by the author
of `research/certified-triangular-entropy-corrected19` (commit e25a5df5958fa46eb14e343efef6d8fb30df284b). Use it for proofs; its floors for the 16-site data are -0.5684406 (J2 = 0) and -0.5283923 (J2 = 1/8).

`c18_J2_0.npz` holds T and X for 18 sites (overlaps of 14, 13, 13 and 10 sites, 616,000 numbers). The condition then needs 35 different sites, which every periodic cell from 100 to 1764 sites has.
A start for L (`L18.npz`, 130 MB, kept outside the repository because of its size; files, hashes and links in `WITNESS-18.md`) saves most of the time:

    OPENBLAS_NUM_THREADS=4 python corrected.py c18_J2_0.npz start=L18.npz single=6 double=3 clip=3e-7     # 25 minutes, 7 GB, with exchange.so
    OPENBLAS_NUM_THREADS=4 python corrected.py c18_J2_0.npz                                               # finds L from zero, about an hour

| 18 sites, J2 = 0 | |
|---|---:|
| value of the search | -0.56794 |
| **proved** (`logs/c18_J2_0.log`, run from a clean copy of commit 074ac21d0) | **-0.5679684** |
| proved before L had settled | -0.5681002 |

`c18_J2_0.125.npz` is the same for J2 = 1/8 (T = 0.034, value of the search -0.52648). It has not been proved yet.

The search (`../../search/entropy/big.py`) had failed to settle before because T was moved together with X. With T fixed at 0.049 the mismatch of the marginals fell from 0.24 to 0.008 in 12 rounds
of 2 minutes. Steps for L longer than one made it worse on 16 sites. Cutting L at 1e-5 of its largest eigenvalue instead of 1e-6 costs 0.007; 3e-7 is slightly better than 1e-6.

## Second checks

- `check_full_space.py`: 10 sites, random X_j and L, in the full 1024-dimensional space with plain matrices and no spin-coupling paths. Agrees to 4e-8, always on the safe side.
- `check_average.py`: product states with random periodic patterns of 9, 16 and 25 spins. K, exactly as the program uses it, averaged over all lattice symmetries, gives the energy per site to 1e-16.
