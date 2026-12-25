# Hubbard floors with five-electron operators on three sites

Proved lower bounds on E0/V of the Hubbard model H = -t sum (c'c + h.c.) - t' sum_diagonal (c'c + h.c.) + U sum n_up n_down, t = 1. The method is that of
`../fermions`; the operators are new. One certificate holds for every periodic or antiperiodic cell with sides of at least 5 sites and for every density; cells
with open edges inherit it.

The choice of the operators follows detochenko's certificate for the 8 by 8 cell (Left to Solve, contribution 346726, "Ground-state energy of the 8 x 8 Hubbard torus"): an electron
is removed at h and dressed by electron-hole pairs at two other sites a and b, with all five spin couplings. That certificate holds for one cell and one density; the code, the relaxation with
a limited range and the certificates here are our own.

## Results

70 of 178 P, PA, O and PO cells get a better floor than the registry, `../fermions` and `../entropy-fermions` have (`floors.csv` lists every cell with the certificates behind its floor). The certificates,
each with floor(n) = floor at n0 + mu (n - n0) for every density n, on every cell with sides of at least 5 sites:

| Certificate | U | t' | n0 | Floor at n0 | Slope mu | Best energy at n0 | Floor of `../fermions` there | Entropy floor there |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| mid_U4_n0875 | 4 | 0 | 0.875 | -1.136533 | 1.1051 | 16 x 16: -1.029162 | -1.160754 |  |
| mid_U8_n0875 | 8 | 0 | 0.875 | -0.862557 | 1.8002 | 16 x 16: -0.760115 | -0.890577 | -0.874033 |
| mid_U8_n1 | 8 | 0 | 1 | -0.575783 | 3.0466 |  | -0.586802 | -0.579707 |
| mid_U8_tm02_n0875 | 8 | -0.2 | 0.875 | -0.852141 | 1.5656 | 16 x 16: -0.7466 | -0.884772 | -0.867060 |

Improved cells, one line per coupling, kind of edges and density, with the largest cell that has a best energy:

| U | t' | Edges | n | Improved cells | Example | Best floor before | New floor | Best energy | Gap |
|---:|---:|---|---:|---:|---|---:|---:|---:|---:|
| -8 | 0 | closed | 0.875 | 2 | square_144_P_63_-8 | -4.086802 | -4.079604 | -4.015900 | 1.6% |
| -8 | 0 | closed | 1 | 1 | square_256_P_128_-8 | -4.586802 | -4.582792 |  |  |
| 4 | 0 | closed | 0.6875 | 1 | square_64_P_22_4 | -1.369775 | -1.363646 | -1.185136 | 15.1% |
| 6 | 0 | closed | 0.8333 | 1 | square_144_P_60_6 | -1.081889 | -1.072385 | -0.925160 | 15.9% |
| 6 | 0 | closed | 0.875 | 1 | square_256_P_112_6 | -1.017394 | -1.011656 | -0.865923 | 16.8% |
| 6 | 0 | closed | 0.8906 | 1 | square_256_P_114_6 | -0.993208 | -0.988882 | -0.840579 | 17.6% |
| 8 | -0.2 | closed | 0.875 | 16 | square_1024_P_448_8_t12_-0.2 | -0.86706 | -0.852228 | -0.747600 | 14.0% |
| 8 | -0.2 | open | 0.875 | 1 | square_256_O_112_8_t12_-0.2 | -0.86706 | -0.852228 | -0.709700 | 20.1% |
| 8 | -0.1 | closed | 0.875 | 1 | square_256_P_112_8_t12_-0.1 | -0.870546 | -0.857349 | -0.737000 | 16.3% |
| 8 | 0 | closed | 0.8281 | 1 | square_256_P_106_8 | -0.966892 | -0.946943 | -0.837877 | 13.0% |
| 8 | 0 | closed | 0.8333 | 1 | rectangular-6x48_288_P_120_8 | -0.956574 | -0.937567 | -0.826060 | 13.5% |
| 8 | 0 | closed | 0.8359 | 1 | square_256_PA_107_8 | -0.951416 | -0.932879 | -0.823329 | 13.3% |
| 8 | 0 | closed | 0.8438 | 1 | square_256_P_108_8 | -0.935939 | -0.918815 | -0.811984 | 13.2% |
| 8 | 0 | closed | 0.8516 | 1 | square_256_P_109_8 | -0.920462 | -0.904750 | -0.798962 | 13.2% |
| 8 | 0 | closed | 0.8594 | 1 | square_256_P_110_8 | -0.904986 | -0.890686 | -0.785301 | 13.4% |
| 8 | 0 | closed | 0.8672 | 1 | square_256_P_111_8 | -0.889509 | -0.876622 | -0.771957 | 13.6% |
| 8 | 0 | closed | 0.875 | 13 | square_1024_P_448_8 | -0.874033 | -0.862557 | -0.758727 | 13.7% |
| 8 | 0 | closed | 0.8828 | 1 | square_256_P_113_8 | -0.858556 | -0.848493 | -0.744552 | 14.0% |
| 8 | 0 | closed | 0.8906 | 1 | square_256_P_114_8 | -0.84308 | -0.834429 | -0.730384 | 14.2% |
| 8 | 0 | closed | 0.8984 | 1 | square_256_P_115_8 | -0.827603 | -0.820364 | -0.715837 | 14.6% |
| 8 | 0 | closed | 0.9062 | 1 | square_256_P_116_8 | -0.812127 | -0.806300 | -0.701353 | 15.0% |
| 8 | 0 | closed | 0.9141 | 1 | square_256_P_117_8 | -0.79665 | -0.792235 | -0.686780 | 15.4% |
| 8 | 0 | closed | 0.9167 | 2 | rectangular-8x48_384_P_176_8 | -0.791491 | -0.787547 | -0.678749 | 16.0% |
| 8 | 0 | closed | 0.9219 | 1 | square_256_P_118_8 | -0.781173 | -0.778171 | -0.672148 | 15.8% |
| 8 | 0 | closed | 0.9375 | 1 | square_256_P_120_8 | -0.75022 | -0.750042 | -0.640529 | 17.1% |
| 8 | 0 | closed | 1 | 8 | square_256_PA_128_8 | -0.579707 | -0.575783 |  |  |
| 8 | 0 | open | 0.875 | 5 | square_256_O_112_8 | -0.874033 | -0.862557 | -0.728000 | 18.5% |
| 8 | 0 | open | 0.8889 | 1 | square_36_O_16_8 | -0.846519 | -0.837554 | -0.657306 | 27.4% |
| 8 | 0 | open | 0.9375 | 1 | rectangular-8x16_128_O_60_8 | -0.75022 | -0.750042 | -0.601880 | 24.6% |
| 8 | 0 | open | 0.9688 | 1 | square_64_O_31_8 | -0.688314 | -0.677997 | -0.532260 | 27.4% |

The gap is (best energy - floor) / |best energy|. "Best floor before" is the better one of the registry and the entropy floor. Cells with open edges have the floor of the torus with twice the open
sides (last remark of the proof). Between couplings the floors are lines between proved points, as in `../fermions`.
Trial cells are left out and must be held back: square_64_O_28_8, rectangular-6x16_96_O_42_8, square_36_P_12_4 and its image square_36_P_24_4. A certificate here also covers them; nobody evaluated it there.

Lifts paid on the momenta of the cells: mid_U4_n0875: used for 1 shapes of cells, 1 without a lift, the largest costs 3.9e-07 per site; mid_U8_n0875: used for 18 shapes of cells, 18 without a lift, the largest costs 3.9e-07 per site; mid_U8_n1: used for 12 shapes of cells, 6 without a lift, the largest costs 7.0e-03 per site; mid_U8_tm02_n0875: used for 16 shapes of cells, 12 without a lift, the largest costs 1.6e-03 per site.

## The proof

The steps are those of `../fermions/REPORT.md`, checked there by a second program and a referee (`../fermions/breaker`). What is different:

1. **Moments.** Products of up to five c' and five c now occur, with up to ten operators that stand alone on their site. Their spins form an invariant tensor of ten spins 1/2 with 42 independent
   components (ballot patterns), all others are integer combinations of them. A basis moment is still the mean of one product of c' and c, so its size is at most 1.
2. **Operators.** For sites a, b, h of a triangle and a permutation (p, q, r) of (a, b, h): sum over s1, s2 of c'(a s1) c'(b s2) c(q s2) c(p s1) c(r up). It is the product of two spin singlets and c(r up), so it has
   spin 1/2 and is the same component as c(r up). The alternating sum over the six permutations vanishes; one of them, (b, a, h), is left out.
3. **Stationarity.** <[H, X]> = 0 for all basis moments X with up to three c' for which the commutator contains only known moments (they have all their sites in a box of 5 by 5). The mean is taken in the
   averaged ground state, where every X may be replaced by the mean over its eight images.
4. **Point operations.** The row of the identity operator in a certificate need not be symmetric under the eight operations of the square. The floor holds all the same (remark of the referee of `../fermions`):
   write the inequality for the state turned by each of the eight operations, on the turned cell; Z(k) is positive on the momenta of both; the mean of the eight inequalities is the claim.

`proof.py` proves each floor in double precision with bounds on all rounding errors, as before.

Cells with open edges: mirrored copies of the ground state of the open cell, each with its spins turned at random, tile a torus with twice the open sides. This is a trial state of the same density, and
hopping between the copies has mean zero, because each copy has a definite number of electrons. So E(open)/V is at least the floor of that torus (step 6 of `../entropy-fermions/REPORT.md`).

## The operators

Everything of `../fermions` stays. New are the operators that remove an electron with spin 1/2 (block h, for both O' O and O O'). An electron leaves site h; (a;b) means that it is accompanied by the
spin singlet c'_a c_b:

| Operators | Narrow set | Wide set |
|---|---:|---:|
| c_h; (h;h) | 2 | 2 |
| c'cc on two sites, distance^2 <= 2, all | 24 | 24 |
| (d;d) and (h;d) up to distance^2 5 (narrow) or 8 (wide) | 24 | 32 |
| c'cc on three sites, sum of the three distances^2 <= 6 | 36 | 36 |
| c'c'ccc on two sites, distance^2 <= 2, all | 32 | 32 |
| c'c'ccc on two sites with the c' on different sites, distance^2 4 and 5 | | 24 |
| c'c'c'cccc on nearest neighbours | 4 | 4 |
| (a;.)(b;.) on three sites h, a, b, five spin couplings, nearest triangles (1,1,2), (1,2,1) and lines (1,1,4), (1,4,1) | 90 | 90 |
| the same for (2,2,4), (2,4,2), (1,5,2), (2,5,1) | | 140 |
| together | 212 | 384 |

The numbers (|a-h|^2, |b-h|^2, |a-b|^2) name the triangles. All products of two triangle operators stay in boxes of 4 by 4 sites, all others in 5 by 5.
There are 140,741 (narrow) and 305,488 (wide) moments, and 830 or fewer equalities (877 of the 34,622 products with up to three c' give a closed stationarity condition at t' = 0, 444 at t' != 0).

What they bring at U = 8, t' = 0, n = 0.875 (energy of the moments on the first grid, not proved): `../fermions` -0.881, narrow -0.8550, wide -0.8451.

The weights of the certificates decay with the range: relative to the diagonal, all entries that need the full 5 by 5 box carry less than 3% (block h) in the root mean square, products of two triangles 0.2%.
So a larger box for them is not worth the cost; more operators are.

## How the certificates are found

`solve.py` alternates between the equalities and the positive matrices as in `../fermions`. New: blocks are split at momenta that a mirror keeps; the maps between entries and matrices are in C++ (`fourier.cpp`);
the equalities no longer need a dense matrix. The search runs on a grid of 9 by 9 momenta first (380 steps from nothing, 220 from a neighbour), goes on with the interpolated matrices on 14 by 14, optionally on 20 by 20, and ends
with 25 polishing steps on 20 by 20 with a margin of 1e-5. The last two parts matter: a certificate polished straight from the 9 by 9 grid was not positive between its momenta and proved only -0.910 to -0.948.

One step on the first grid takes about 0.45 s (narrow) or 1.3 s (wide) on one busy core; a narrow certificate takes 6 to 9 minutes, a wide one about 30.

## Checks

- `tests/tables.py`: 23,064 random entries of all blocks (the wide set, up to ten unpaired spins) and 400 closed commutators for each part of H against Wick's theorem in a random mixed Gaussian state
  with polarised spins, averaged over spin rotations; the products are evaluated without normal ordering by the program of the referee of `../fermions`. Largest error 3.6e-15.
- Spectra of the blocks split by mirrors equal those of the full complex matrices, and the two fast maps are adjoint to each other (random input, 2e-12).
- `proof.py` forms Z(k) on its own, without the C++ maps and without the split by mirrors. The only change to it: the Cholesky factorization is tried before eigenvalues are computed.
- `tests/check_small.py`: certificates with boxes of 3 by 3 sites and the nearest triangles, searched, proved and compared with exact energies of 7 cells of 9 to 16 sites (rectangles, antiperiodic
  directions, other densities than the search) at U = 8: all floors lie below the exact energies, by 0.22 to 0.59, so this test is loose. The second half (U = 4, t' = -0.3) was cut off by the time limit.
- `replay.py` proves the floors of the 12 certificates of `../fermions` with the changed code and gets the same numbers.

## What failed, what is unfinished

- **The wide set is not converged.** For U = 8, t' = 0, n = 0.875 its moments stand at -0.8495, better than the narrow set (-0.857 to -0.859), but the certificate after 160 steps on the 14 by 14 grid proves only -0.8697, less than the narrow one.
  A longer run on 20 by 20 momenta was killed for lack of memory (about 4.5 GB, while other programs were running). Its matrices are in `build/` (not in the repository).
- Certificates end 0.003 to 0.008 below the energy of the moments. Ninety more steps on the finest grid brought 0.0018 at t' = -0.2 (from -0.853924 to -0.852140).
- **U = 4 gains nothing yet.** The narrow set has value -1.1365 at n = 0.875 (moments -1.102, `../fermions` -1.160754), but Z(k) is not positive between the 20 by 20 momenta, and the lifts eat it up (-1.18 to -1.21 on cells). With a
  margin of 8e-5 on the grid there are no lifts, but the value falls to -1.160458. The Fermi surface is sharper there; polishing on about 30 by 30 momenta with the small margin should keep most of the gain. Not done.
- The certificate for U = 8, n = 1 pays lifts on some cells (-0.5758 without, up to -0.5828 with them).
- U = 12: the narrow set reaches -0.765 (moments) and -0.744 (floor on the 9 by 9 grid alone), so it cannot beat the entropy floor -0.728281 of `../entropy-fermions` at t' = 0. No certificate was made.
- Expected from detochenko's certificate for one cell (-0.8035 on 8 by 8 sites): a universal floor near -0.81. This was too optimistic. That certificate also uses the fixed particle number and the
  few momenta of one cell; a universal one cannot.
- Operators scaled to norm 1 in the state of a first short run, as in `../fermions`, slow this search down; the plain operators are used throughout.

## What is not checked

- Nobody has attacked this folder yet. The tables were tested with Wick's theorem, not against a second expansion program; exact ground states of 8 sites (`tests/check_exact.py`, adapted) were not run.
- Double precision with stated error bounds, not exact arithmetic.
- Entropy floors and registered floors in `cells.csv` are those of 2026-12-25 01:43 UTC.

## Replay

    python3 replay.py                  proves all floors from certificates/ and ../fermions/certificates and writes floors.csv (about 5 minutes on a busy core)
    python3 tests/tables.py 3000 1     expansion tables against Wick's theorem (90 seconds)
    python3 tests/check_small.py       small certificates against exact energies (2 minutes for the first half)
    python3 certify.py NAME '{"wide": "narrow", "U": 8, "density": 0.875}'      searches a certificate

`middle.npy` holds the numbers that are subtracted from the operators of the block n0 in the search. A certificate stores its own numbers.
