# Floors from one cluster and one entropy condition

Energy per site, H = sum J S_a.S_b with S = sigma/2. Every floor holds for the infinite lattice and for every listed periodic cell.
The idea (weak monotonicity as a condition in a cluster bound) comes from the project's thread on the triangular magnet.

## Results

| instance (sites) | old floor | new floor | best energy | gap | certificate |
|---|---:|---:|---:|---:|---|
| Heisenberg/kagome-6x6_108_P | -0.4490322 | -0.4465494 | -0.4367880 | 2.23% | kagome16 |
| Heisenberg/kagome-8x8_192_P | -0.4490322 | -0.4465494 | -0.4362520 | 2.36% | kagome16 |
| Heisenberg/kagome-10x10_300_P | -0.4490322 | -0.4465494 | -0.4359470 | 2.43% | kagome16 |
| Heisenberg/kagome-12x12_432_P | -0.4490322 | -0.4465494 | -0.4358130 | 2.46% | kagome16 |
| Heisenberg/kagome-2r3x2r3-4x4_576_P | none | -0.4465494 | -0.4287200 | 4.16% | kagome16 |
| Heisenberg/kagome-14x14_588_P | -0.4490322 | -0.4465494 | -0.4357490 | 2.48% | kagome16 |
| Heisenberg/kagome-16x16_768_P | -0.4490322 | -0.4465494 | -0.4352100 | 2.61% | kagome16 |
| Heisenberg/kagome-18x18_972_P | -0.4490322 | -0.4465494 | -0.4321800 | 3.32% | kagome16 |
| Heisenberg/kagome-20x20_1200_P | -0.4490322 | -0.4465494 | -0.4287177 | 4.16% | kagome16 |
| Heisenberg/kagome-24x24_1728_P | -0.4490322 | -0.4465494 | -0.4287250 | 4.16% | kagome16 |
| Heisenberg/kagome-28x28_2352_P | -0.4490322 | -0.4465494 | -0.4287110 | 4.16% | kagome16 |
| Heisenberg/shuriken_96_P | -0.4585040 | -0.4493778 | -0.4399819 | 2.14% | shuriken14 |
| Heisenberg/shuriken_216_P | -0.4585040 | -0.4493778 | -0.4394911 | 2.25% | shuriken14 |
| Heisenberg/shuriken_384_P | -0.4585040 | -0.4493778 | -0.4385800 | 2.46% | shuriken14 |
| Heisenberg/honeycomb-7x7_98_P | none | -0.5539360 | -0.5459670 | 1.46% | honeycomb14b |
| J1J2/honeycomb-7x7_98_P_0.2 | none | -0.4596626 | -0.4538000 | 1.29% | honeycomb14_J2 |
| ShastrySutherland/square_144_P_J0.7_Jd1 | -0.4072879 | -0.3995658 | -0.3835935 | 4.16% | shastry7_15 |
| ShastrySutherland/square_256_P_J0.7_Jd1 | -0.4072517 | -0.3995658 | -0.3860799 | 3.49% | shastry7_15 |
| ShastrySutherland/square_64_P_J0.8_Jd1 | -0.4667940 | -0.4584777 | -0.4498290 | 1.92% | shastry8_15 |
| ShastrySutherland/square_100_P_J0.8_Jd1 | -0.4667940 | -0.4584777 | -0.4493419 | 2.03% | shastry8_15 |
| ShastrySutherland/square_144_P_J0.8_Jd1 | -0.4667940 | -0.4584777 | -0.4490780 | 2.09% | shastry8_15 |
| ShastrySutherland/square_196_P_J0.8_Jd1 | -0.4667940 | -0.4584777 | -0.4489289 | 2.13% | shastry8_15 |
| ShastrySutherland/square_256_P_J0.8_Jd1 | -0.4667940 | -0.4584777 | -0.4488810 | 2.14% | shastry8_15 |
| ShastrySutherland/square_324_P_J0.8_Jd1 | -0.4667940 | -0.4584777 | -0.4488590 | 2.14% | shastry8_15 |
| Heisenberg/pyrochlore-2x2x2_128_P | none | -0.5429413 | -0.4926432 | 10.21% | pyrochlore13 |
| Heisenberg/pyrochlore-3x3x3_432_P | none | -0.5429413 | -0.4885100 | 11.14% | pyrochlore13 |
| Heisenberg/pyrochlore-4x4x4_1024_P | none | -0.5429413 | -0.4880021 | 11.26% | pyrochlore13 |

Replay: `python3 check.py certificates/NAME.npz` (numpy and g++; seconds up to 14 sites; kagome16 took 17 minutes and 2.4 GB on the loaded machine).
kagome16 stores no L (8 MB); the checker computes it again, so its last two digits may differ on another machine. Any L gives a valid floor.
The registry now has a better kagome floor, -0.445976, from the same 16 sites searched further by the thread on the triangular magnet (key ENT16K, `research/triangular-bounds/kagome` on branch `claude/project-thread-qqz0nh`); kagome16 stays as history.
Since the table was written, two best energies went down: shuriken_384 to -0.43899 (gap 2.37%) and pyrochlore-3x3x3_432 to -0.48877 (11.08%). On the three pyrochlore cells the registry now has a better floor by others,
-0.5303575 (key PY-EXT333166, from the open entry #333166 of Left to Solve); the best energies there are 7.7% to 8.7% above it.
Search: `python3 run.py NAME SECONDS ITERATIONS`, then `python3 run.py NAME polish 60`. Shape ranking: `python3 shapes.py kagome 13 4 25 1,0`.

## Proof

Notation: G is the space group of the infinite lattice. A periodic cell is the lattice modulo a group of translations M, N its number of sites.

1. **Averaged state.** Let psi be a ground state on the cell (for the infinite lattice: any translation-invariant ground state).
   For g in G the image of the cluster C under g, taken modulo M, has distinct sites in every orientation (checked), so psi has a
   marginal on it. Pull it back to C with g, and average over the finite set of cosets M g. Call the result rho. No symmetry of psi
   or of the cell is needed, so long narrow cells are fine.
2. **Energy.** Let K be an operator on C whose average over G is H per site. Then tr K rho = E0/N. Here K is a sum of w_ab S_a.S_b
   over bonds in C, where the weights of each class of bonds add up to its coupling per site, plus operators X on R minus the
   same X on h(R), for R, h(R) in C and h in G. The last terms cancel because replacing g by g h only reorders the average.
3. **Entropy condition.** Let c be a subset of C and A = C - c. Suppose some i in G maps c to itself and A to a set without common
   sites with A, and the sites of A, c, i(A) stay distinct on the cell in every orientation. Weak monotonicity (strong subadditivity)
   says S(gA + gc) - S(gA) + S(giA + gc) - S(giA) >= 0 for every state. So the average over g of S(c|A) is >= 0,
   and since S(c|A) is concave in the state, S(c|A) >= 0 in rho too.
4. **Certificate.** For any T > 0 and any Hermitian L on A put M = average over the symmetries of C of (-K/T + L). Then
   E0/N >= -T ln lambda_max(Y), Y = D ln[e^L](tr_c e^M), that is Y_ij = R_ij (l_i - l_j)/(e^{l_i} - e^{l_j}) in the eigenbasis of L,
   with R = tr_c e^M. Reason: rho is invariant under the symmetries of C, so
   tr K rho >= tr K rho - T S(c|A) = T [tr rho ln rho - tr rho (M - L + ln rho_A)] >= -T ln tr exp(M - L + ln rho_A) (Gibbs).
   g(s) = tr exp(M - L + ln s) is concave (Lieb) and homogeneous of degree one, hence g(rho_A) <= tr[g'(e^L) rho_A] <= lambda_max(Y).

Which symmetry i gives the condition:

| lattice | c | i | A |
|---|---|---|---|
| chain, kagome, pyrochlore | one site | inversion about c | the other sites of one triangle (tetrahedron) at c and what lies on that side |
| shuriken | a site between two squares | rotation by 180 degrees about c | the square on one side of c, and the next square |
| honeycomb | a bond | inversion about the middle of the bond | a hexagon that contains one end of the bond, and its legs |
| Shastry-Sutherland | a dimer | rotation by 180 degrees about its middle | the half plane beside the dimer |

A single site of the honeycomb or Shastry-Sutherland lattice has only a mirror (and a threefold axis on the honeycomb). The mirror
keeps the strongest bond of c in place, so that partner could not be in A; the pair has a true half plane.

## Rounding errors (check.py)

u = 2^-53, |.| the Frobenius norm unless stated. polar(V) >= |V^T V - 1| bounds the distance from V to the nearest orthogonal V'.

a. Sites, symmetries, bond weights, disjointness and periodic cells are integers and fractions. The operators X are stored as
   16-bit integers times powers of two, so they are exact, and any X is allowed.
b. Operators are matrices in the basis of coupling paths, one per total spin. An exchange of two neighbouring spins is a rotation of
   pairs of rows, and costs at most 8 u |A|. Each placement of an operator and each average over the symmetries of C is a counted
   number of exchanges and additions. Total: |computed M - M| <= e1.
c. L is defined as V' diag(l) V'^T from floating-point l and V. The matrix used for it is off by e2 (products, polar(V)).
d. M' = W' diag(m) W'^T from the computed eigenvectors W replaces the computed M. The distance e3 is the measured residual
   |M - W m W^T| plus the error of that product plus 2 polar(W) max|m|.
e. If |M - M'| <= e in operator norm then tr exp(M + ...) <= e^e tr exp(M' + ...). So b, c, d only cost T (e1 + e2 + e3) in energy
   (at most 2e-9 for the certificates here) and never enter an exponential. Step 4 needs the symmetry of the cluster only for rho, so M' need not have it.
f. R = tr_c e^M' is computed with an error delta in operator norm: 2 polar(W) + rounding of f f^T, times 2^(sites in c). The partial trace
   and R -> Y keep the order of operators, hence Y <= (computed Y) + delta e^-L + 1e-12 |Y|. L never goes below 1e-7 of its top
   (1e-6 for 15 sites and more), which keeps delta e^-L small. L is part of the certificate up to 15 sites; for 16 sites the checker
   lets the search program compute it (floating point, not trusted).
g. lambda_max(Y) <= t is proved by a Cholesky factor of t - Y in floating point (Rump): t + gam/(1 - gam) tr(t - Y).
h. Assumed: IEEE double precision, sums in any order (gam(n) = 1.01 n u covers them), and relative errors below 1e-14 of the
   library's exp, sinh and sqrt.

## Checks

- **Exact ground states** (`python3 exact.py`): Lanczos on skew cells of 14 to 20 sites, marginal averaged over all orientations and
  translations, certificate with nonzero X. tr K rho = E0/N to all 9 printed digits, S(c|A) > 0 and floor < E0/N in every case:

| lattice | cell | cluster | E0/N = tr K rho | S(c\|A) | floor |
|---|---:|---:|---:|---:|---:|
| chain | 14 | 7 | -0.447396395 | 0.0086 | -0.4480958 |
| Shastry J = 0.7 | 20 | 6 | -0.386718710 | 0.4439 | -0.4746128 |
| honeycomb J1 | 18 | 7 | -0.560953658 | 0.1810 | -0.5823032 |
| honeycomb J2 = 0.2 | 18 | 7 | -0.459019792 | 0.2480 | -0.4855782 |
| kagome | 18 | 5 | -0.447126154 | 0.2328 | -0.4809768 |
| shuriken | 18 | 5 | -0.447534260 | 0.2278 | -0.4823450 |
| pyrochlore | 20 | 6 | -0.523976921 | 0.2181 | -0.5818795 |

- **40 digits** (`python3 highprec.py NAME`): the whole certificate evaluated again with mpmath and dense exchange matrices.
  Kagome 7 sites -0.4830133336336567 (check.py: -0.4830133336427), Shastry 6 sites -0.4746379857494611 (-0.4746379857570),
  chain 7 sites -0.4480851231586405 (-0.4480851539888). The proved value is always the lower one.
- **All spin states** (`python3 fullspace.py certificates/kagome11.npz`): the 11-site certificate evaluated with dense matrices of 2^11
  states, where paths only serve to read X and L: -0.4530544 (check.py: -0.4530546).
- **Known values**: chains of 5, 7, 9 spins agree with the table in the triangular thread's METHOD.md.
- **Periodic cells**: check.py refuses the 7-site chain cluster on a ring of 12 sites (c, A and i(A) need 13) and accepts 13.

## How the numbers were found

- K has all the freedom of the marginals: X lives on the largest overlaps of C with its images under G. Overlaps are taken in order of
  size until all triples of sites that G makes equivalent are linked (2 to 6 overlaps). More overlaps gave less than 1e-5.
- Best shapes (c in brackets; coordinates in run.py). Kagome: five triangles round a hexagon (a corner of the first), then more
  triangles on the far side, seven for 14 sites and eight for 16. Shuriken: two squares with their triangles and one common tip (another
  tip). Honeycomb: a hexagon with its six legs (one leg), and one more bond at the end of another leg. Shastry-Sutherland: rows of 4
  sites beside the dimer (the dimer), 5 in one row for 15 sites. Pyrochlore: a tetrahedron with three more on its other corners (the free corner).
- L, X and ln T are iterated together with Anderson acceleration; 25 to 40 steps from scratch. A mirror of C halves the matrices.
- The proved value is lower than the value of the iteration by T times the spread of Y, which falls about like 1/steps. Hence the polishing.
  kagome16 is not fully converged: search value -0.44591 after 26 steps of 27 seconds, proved -0.44655. More steps would gain up to 0.0005,
  the 15-site clusters of Shastry-Sutherland about 0.0002, and pyrochlore13 up to 0.002 (search -0.54074, proved -0.54294).

Best value found per cluster size (search values, not certificates):

| sites | chain | kagome | shuriken | pyrochlore | honeycomb J1 | Shastry J = 0.7 | Shastry J = 0.8 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | -0.45356 | -0.48097 | -0.48236 | -0.61347 (4) | -0.60490 | -0.47653 | |
| 7 | -0.44808 | -0.46545 | -0.46347 | -0.55780 | -0.57554 | -0.44318 | |
| 8 | | | -0.45619 | | -0.56820 | -0.42368 | |
| 9 | -0.44602 | -0.45839 | -0.45707 | | -0.56476 | -0.41894 | |
| 10 | | | -0.45234 | -0.54597 | -0.56050 | -0.41311 | |
| 11 | -0.44503 | -0.45300 | -0.45330 | | -0.55800 | -0.40900 | |
| 12 | | -0.45164 | -0.45101 | | -0.55607 | -0.40622 | -0.46451 |
| 13 | | -0.44900 | | -0.54074 | -0.55512 | -0.40284 | |
| 14 | | -0.44767 | -0.44923 | | -0.55389 | -0.40134 | -0.46068 |
| 15 | | | | | | -0.39947 | -0.45831 |
| 16 | | -0.44591 | | | | | |

Exact chain: -0.443147. The distance to the best known energy falls about like n^-1.7 with the number of sites n for kagome, honeycomb and
Shastry-Sutherland, n^-2.1 for the chain and n^-0.9 for shuriken. Half the present distance needs about 1.5 times as many sites (24 for
kagome), and every site costs four times the memory and about five times the time.

The overlap terms X are essential everywhere except in the chain (search values, equal weights for equivalent bonds):

| lattice | sites | with X | without X |
|---|---:|---:|---:|
| chain | 9 | -0.44602 | -0.44601 |
| kagome | 11 | -0.45300 | -0.52439 |
| shuriken | 10 | -0.45238 | -0.48021 |
| honeycomb J1 | 12 | -0.55607 | -0.61660 |
| Shastry J = 0.7 | 12 | -0.40622 | -0.47749 |
| Shastry J = 0.8 | 12 | -0.46451 | -0.54629 |

## What failed, or gave little

- **More terms in K.** Overlaps beyond those that link all triples: below 1e-5. Commutators [H, O] with O a product of two exchanges
  minus its adjoint, on the inner sites of the cluster: kagome 11 sites +5e-5, shuriken 12 sites +1e-4, honeycomb 12 sites +3e-5,
  Shastry 12 sites +7e-5 (J = 0.7) and +1.1e-4 (J = 0.8). One more site gives ten times as much. The code was removed.
- **Two entropy conditions at once** (two clusters linked by overlaps, each with its own c and T): kagome 11 + 11 sites -0.45212 against
  -0.45300 for one cluster, at twice the cost; 12 sites in one cluster give -0.45164.
- **Pyrochlore.** 13 sites give -0.5407 at best, below the registered -0.5303575 (a 25-site cluster without entropy). Three dimensions
  need more sites on every side of c; a 16-site cluster (one more tetrahedron) was not run, my guess is about -0.535.
- **Shastry-Sutherland.** The best T is only 0.011 at 14 to 15 sites (0.03 to 0.06 for the other lattices in two dimensions), so the condition can add
  at most T max|S(c|A)|, a few thousandths. The rest of the gain over the old floor comes from the cluster and the overlap terms.
  The bound without the condition was not computed.
- **Starting from the solution of a smaller cluster** needed more steps than a cold start. Nesterov momentum for L was worse than Anderson.
- **Odd sizes on the shuriken lattice.** The best shapes of 9 and 11 sites are worse than those of 8 and 10, so 15 sites were not tried after
  14. The next size would be 16.

## Unchecked

- check.py and the search share the routines of the path basis (paths.py, words.cpp). They were tested against exact ground states
  (clusters of up to 7 sites), 40-digit matrices (7 sites) and all spin states (11 sites), not independently for 14 to 16 sites.
- kagome16 was checked before the last clean-up of check.py (an unused option for sharing one T between clusters was removed). All other
  certificates were checked again with the final version, with unchanged floors; kagome16 (17 minutes) was not.
- The accuracy of the library functions exp, sinh and sqrt is assumed (relative error below 1e-14), not proved.
- Old floors and best energies are taken from the registry and the benchmark list; they were not recomputed.
- Pyrochlore: the registered external 25-site certificate (-0.5303575) may well hold on the cells of 128, 432 and 1024 sites too, and would then
  replace the floors given here. Its geometry was not tested on them.
- No other person has read the proof.

## Files

| file | content |
|---|---|
| check.py | the proof from a certificate (geometry in integers, largest eigenvalue with counted rounding errors) |
| lattices.py | lattices as integer points, space groups, bond classes, periodic cells |
| paths.py, words.cpp | matrices of rotation-invariant operators in the basis of coupling paths, exchanges of spins |
| search.py | the search: overlaps, fixed point for X, L and T |
| export.py | writes a certificate |
| run.py | named clusters and cells, search and polishing |
| shapes.py | ranking of cluster shapes |
| exact.py, highprec.py, fullspace.py | checks against exact ground states, 40 digits, and all 2^n spin states |
