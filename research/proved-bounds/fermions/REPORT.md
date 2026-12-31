# Hubbard floors from sums of squares of fermion operators

Proved lower bounds on E0/V of the Hubbard model H = -t sum (c'c + h.c.) - t' sum_diagonal (c'c + h.c.) + U sum n_up n_down, t = 1, on periodic
(P) and periodic/antiperiodic (PA) cells. One certificate holds for every cell whose sides are at least its box (5 sites, or 4) and for every density.

## Results

145 of 159 P and PA cells got a better floor than the registry had at 22:14 UTC; `floors.csv` lists every cell. (By the time of the registration 131 of them were still better; many have been
replaced since by `../entropy-fermions` and `../fermions-wide`.) **The 8 by 8 cell with 28+28 electrons at U = 8, the first
target, is not among them** (see What failed). One line per coupling and density, with the largest improved cell that has a best energy:

| U | t' | n | Improved cells | Example | Old floor | New floor | Best energy | Gap |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
| -8 | 0 | 0.875 | 2 | square_144_P_63_-8 | -4.236094 | -4.086802 | -4.015900 | 2% |
| -8 | 0 | 1 | 1 | square_256_P_128_-8 | -4.736094 | -4.586802 |  |  |
| -4 | 0 | 0.7812 | 1 | square_64_P_25_-4 | -2.635600 | -2.528254 |  |  |
| -4 | 0 | 0.875 | 2 | square_256_P_112_-4 | -2.922894 | -2.715754 |  |  |
| -4 | 0 | 1 | 2 | square_256_P_128_-4 | -3.173489 | -2.965754 |  |  |
| -2 | 0 | 0.875 | 2 | square_144_P_63_-2 | -2.261374 | -2.159444 |  |  |
| 2 | 0 | 0.8333 | 1 | square_144_P_60_2 | -1.457749 | -1.403308 | -1.295000 | 8% |
| 2 | 0 | 1 | 12 | square_256_PA_128_2 | -1.403792 | -1.287903 |  |  |
| 4 | 0 | 0.4375 | 1 | square_64_P_14_4 |  | -1.199525 | -1.071478 | 12% |
| 4 | 0 | 0.6875 | 1 | square_64_P_22_4 | -1.401510 | -1.369775 | -1.185136 | 16% |
| 4 | 0 | 0.7812 | 1 | square_64_P_25_4 | -1.284693 | -1.265264 | -1.130480 | 12% |
| 4 | 0 | 0.8 | 1 | square_100_P_40_4 | -1.338263 | -1.244362 | -1.112605 | 12% |
| 4 | 0 | 0.8056 | 1 | square_144_P_58_4 | -1.335674 | -1.238169 | -1.107648 | 12% |
| 4 | 0 | 0.8333 | 2 | square_144_P_60_4 | -1.316086 | -1.207203 | -1.075100 | 12% |
| 4 | 0 | 0.875 | 1 | square_256_P_112_4 | -1.284144 | -1.160754 | -1.029162 | 13% |
| 4 | 0 | 0.8906 | 1 | square_256_P_114_4 | -1.270832 | -1.143336 | -1.008494 | 13% |
| 4 | 0 | 1 | 12 | square_256_PA_128_4 | -1.181226 | -0.965754 |  |  |
| 6 | 0 | 0.8333 | 1 | square_144_P_60_6 | -1.174422 | -1.087026 | -0.925160 | 17% |
| 6 | 0 | 0.875 | 1 | square_256_P_112_6 | -1.121368 | -1.025665 | -0.865923 | 18% |
| 6 | 0 | 0.8906 | 1 | square_256_P_114_6 | -1.100806 | -1.002655 | -0.840579 | 19% |
| 6 | 0 | 1 | 13 | square_256_PA_128_6 | -0.958660 | -0.734237 |  |  |
| 8 | -0.3 | 0.875 | 1 | square_256_P_112_8_t12_-0.3 | -1.244663 | -0.951925 | -0.737520 | 29% |
| 8 | -0.2 | 0.875 | 16 | square_1024_P_448_8_t12_-0.2 | -1.148814 | -0.884772 | -0.747600 | 18% |
| 8 | -0.1 | 0.875 | 1 | square_256_P_112_8_t12_-0.1 | -1.054585 | -0.887674 | -0.737000 | 20% |
| 8 | 0 | 0.625 | 1 | square_16_P_5_8 | -1.379835 | -1.369868 |  |  |
| 8 | 0 | 0.8281 | 1 | square_256_P_106_8 | -1.041820 | -0.976383 | -0.837877 | 17% |
| 8 | 0 | 0.8333 | 1 | rectangular-6x48_288_P_120_8 | -1.032758 | -0.966849 | -0.826060 | 17% |
| 8 | 0 | 0.8359 | 1 | square_256_PA_107_8 | -1.028123 | -0.962082 | -0.823329 | 17% |
| 8 | 0 | 0.8438 | 1 | square_256_P_108_8 | -1.014217 | -0.947781 | -0.811984 | 17% |
| 8 | 0 | 0.8516 | 1 | square_256_P_109_8 | -1.000311 | -0.933480 | -0.798962 | 17% |
| 8 | 0 | 0.8594 | 1 | square_256_P_110_8 | -0.986404 | -0.919179 | -0.785301 | 17% |
| 8 | 0 | 0.8672 | 1 | square_256_P_111_8 | -0.972498 | -0.904878 | -0.771957 | 17% |
| 8 | 0 | 0.875 | 16 | square_1024_P_448_8 | -0.958592 | -0.890577 | -0.758727 | 17% |
| 8 | 0 | 0.8828 | 1 | square_256_P_113_8 | -0.944686 | -0.876276 | -0.744552 | 18% |
| 8 | 0 | 0.8906 | 1 | square_256_P_114_8 | -0.930780 | -0.861974 | -0.730384 | 18% |
| 8 | 0 | 0.8984 | 1 | square_256_P_115_8 | -0.916874 | -0.847673 | -0.715837 | 18% |
| 8 | 0 | 0.9062 | 1 | square_256_P_116_8 | -0.902967 | -0.833372 | -0.701353 | 19% |
| 8 | 0 | 0.9141 | 1 | square_256_P_117_8 | -0.889061 | -0.819071 | -0.686780 | 19% |
| 8 | 0 | 0.9167 | 2 | rectangular-8x48_384_P_176_8 | -0.884426 | -0.814304 | -0.678749 | 20% |
| 8 | 0 | 0.9219 | 1 | square_256_P_118_8 | -0.875155 | -0.804770 | -0.672148 | 20% |
| 8 | 0 | 0.9375 | 1 | square_256_P_120_8 | -0.847343 | -0.776168 | -0.640529 | 21% |
| 8 | 0 | 1 | 12 | square_256_PA_128_8 | -0.736093 | -0.586802 |  |  |
| 10 | 0 | 0.8333 | 1 | square_144_P_60_10 | -1.032759 | -0.914710 | -0.761790 | 20% |
| 12 | -0.5 | 0.875 | 2 | rectangular-6x48_288_P_126_12_t12_-0.5 | -1.373074 | -0.839587 | -0.626100 | 34% |
| 12 | -0.45 | 0.875 | 2 | rectangular-6x48_288_P_126_12_t12_-0.45 | -1.340800 | -0.832757 | -0.620200 | 34% |
| 12 | -0.4 | 0.875 | 2 | rectangular-6x48_288_P_126_12_t12_-0.4 | -1.297428 | -0.825927 | -0.616200 | 34% |
| 12 | -0.35 | 0.875 | 2 | rectangular-6x48_288_P_126_12_t12_-0.35 | -1.253563 | -0.819098 | -0.613500 | 34% |
| 12 | -0.3 | 0.875 | 2 | rectangular-6x48_288_P_126_12_t12_-0.3 | -1.209698 | -0.812268 | -0.611800 | 33% |
| 12 | -0.2 | 0.875 | 2 | rectangular-6x48_288_P_126_12_t12_-0.2 | -1.133560 | -0.798608 | -0.615782 | 30% |
| 12 | -0.1 | 0.875 | 2 | rectangular-6x48_288_P_126_12_t12_-0.1 | -1.046963 | -0.784948 | -0.622028 | 26% |
| 12 | 0 | 0.875 | 1 | rectangular-6x48_288_P_126_12 | -0.958593 | -0.771288 | -0.631560 | 22% |
| 12 | 0.05 | 0.875 | 1 | rectangular-6x48_288_P_126_12_t12_0.05 | -1.016828 | -0.779857 | -0.636951 | 22% |
| 12 | 0.1 | 0.875 | 1 | rectangular-6x48_288_P_126_12_t12_0.1 | -1.075063 | -0.788425 | -0.643207 | 23% |
| 12 | 0.15 | 0.875 | 1 | rectangular-6x48_288_P_126_12_t12_0.15 | -1.127384 | -0.796993 | -0.649999 | 23% |
| 12 | 0.2 | 0.875 | 1 | rectangular-6x48_288_P_126_12_t12_0.2 | -1.177831 | -0.805561 | -0.657689 | 22% |
| 12 | 0.25 | 0.875 | 1 | rectangular-6x48_288_P_126_12_t12_0.25 | -1.228333 | -0.814130 | -0.666900 | 22% |
| 15 | 0 | 0.8333 | 1 | square_144_P_60_15 | -1.032759 | -0.862572 | -0.666900 | 29% |

The gap is (best energy - floor) / |best energy|. The certificates, each with floor(n) = floor at n0 + mu (n - n0):

| Certificate | U | t' | n0 | Floor at n0 | Slope mu | Sides at least |
|---|---:|---:|---:|---:|---:|---:|
| U2_n1 | 2 | 0 | 1 | -1.287903 | 1.0053 | 5 |
| U4_n0875 | 4 | 0 | 0.875 | -1.160754 | 1.1148 | 5 |
| U4_n1 | 4 | 0 | 1 | -0.965754 | 1.9478 | 5 |
| U6_n1 | 6 | 0 | 1 | -0.734237 | 2.8238 | 5 |
| U8_tm02_n0875 | 8 | -0.2 | 0.875 | -0.884772 | 1.6054 | 5 |
| U8_n0875 | 8 | 0 | 0.875 | -0.890577 | 1.8305 | 5 |
| box4_U8_n0875 | 8 | 0 | 0.875 | -0.908293 | 1.8463 | 4 |
| U8_n1 | 8 | 0 | 1 | -0.586802 | 3.5205 | 5 |
| box4_U8_n1 | 8 | 0 | 1 | -0.601620 | 3.5454 | 4 |
| U12_tm05_n0875 | 12 | -0.5 | 0.875 | -0.839587 | 2.1699 | 5 |
| U12_n0875 | 12 | 0 | 0.875 | -0.771288 | 2.1908 | 5 |
| U12_tp025_n0875 | 12 | 0.25 | 0.875 | -0.814129 | 2.6886 | 5 |

## The proof

Let the state be the projector on the ground states of a cell in the sector (N_up, N_down), averaged over spin rotations and divided by its trace. It has
the translations of the cell, spin rotations, a fixed particle number, and it is real.

1. **Moments.** Products of c' and c are normal ordered. The spins of the operators that stand alone on their site form an invariant tensor, whose
   components on ballot patterns are a basis (1, 2, 5, 14 numbers for 2, 4, 6, 8 operators). A basis moment is the mean of one product of c' and c,
   so its size is at most 1. All other components are integer combinations (`words.cpp`).
2. **Operators** (one component per spin multiplet, all translates): c_a; c'_a c_b c_c with spin 1/2 and 3/2 on up to three nearby sites; pairs c_a c_b;
   c'_a c_b with spin 0 and 1; c'c'cc on bonds and diagonals with spin 0, 1, 2; all operators of five to eight fermions on a bond, so that every operator
   on two neighbouring sites is included; the identity. For the operators that change the particle number both O' O and O O' are used.
3. **Gram matrices.** G(k) = sum_r e^(ikr) <O_i' T_r O_j> is positive for every momentum of the cell (shifted momenta for odd operators in an
   antiperiodic direction).
4. **Locality.** The certificate Z(k) = sum_r Z_r e^(ikr) has entries only where all sites of O_i' T_r O_j fit into a box of 5 by 5 sites (smaller for
   larger operators). Such products obey the same algebra on every cell with sides >= 5. So the sum over k of tr Z(k) G(k) is the same combination of
   moments on all these cells. The identity operator enters only at k = 0; its row scales with the root of the volume, which does not change
   whether Z(0) is positive.
5. **Symmetry.** The certificates use means over the eight operations of the square, also on rectangles and PA cells. This needs no exact symmetry of Z (the row of the
   identity operator has it only to 6e-10, as the referee found): write the inequality for the ground state turned by each of the eight operations, on the turned cell.
   Z(k) is positive on the momenta of all of these cells, the energy per site is the same, and the mean of the eight inequalities is the claim.
6. **Equalities.** Density: sum_s <c'_s c_s> = n, with multiplier mu. Stationarity: <[H, X]> = 0 for one- and two-electron operators X.
7. **The floor.** Energy = sum tr Z G + equalities + r_0 + sum r_m y_m. Every leftover r_m costs at most its size. Where Z(k) is not positive on the momenta of
   a cell, a multiple of the identity is added; it costs that number times the mean of sum O_i' O_i. So floor(n) = value + mu (n - n0) - lifts.
8. **Other parameters.** At fixed particle numbers E0 is concave in (U, t'), so lines and triangles between floors of one cell are floors (the exact free energy
   at U = 0 included); E0 does not decrease with U; on bipartite cells with t' = 0, E(-U; a, b) = E(U; a, V - b) - U a.

`proof.py` does step 7 in double precision: a Cholesky factorization proves each Z(k) + d positive, with a bound on all rounding errors, and the
rounding of the moment coefficients is bounded by counting operations. Printed floors are rounded down.

## How the certificates are found

`solve.py` only proposes. It alternates between the equalities and the positive matrices (Douglas-Rachford splitting with Anderson acceleration): first
with operators scaled to norm 1, where the moments converge, then with plain operators and small penalties, where Z converges. The last step projects Z in turn
on the identity and on the matrices that are positive on a 20 by 20 grid of momenta with a margin of 1e-5. After it Z(k) was positive on all momenta of
all cells for 11 of the 12 certificates, so their floors pay no lift. U2_n1 pays on 26 of 56 cells (up to 0.04); there the line between U = 0 and U4_n1 is
better. One certificate takes 3 to 5 minutes from scratch and about 95 seconds from a neighbouring one, on one core. U2_n1 and U8_n1 got further polishing
steps by hand, so `certify.py` does not give exactly these two again; `replay.py` proves them like the others.

## What each class of operators brought

Floors for the 4 by 4 cell alone with 7+7 electrons at U = 8 (exact energy -0.7418, literature value from memory). These were calibration runs; their
certificates are not stored.

| Operators | Floor | Gain |
|---|---:|---:|
| c, cc, c'c (the usual P, Q, G conditions) | -0.99383 | |
| and c'cc on sites and bonds, c'c'cc on bonds | -0.84990 | 0.144 |
| and c'cc on three sites up to distance 2 | -0.84588 | 0.004 |
| and all operators of five to eight fermions on a bond | -0.82685 | 0.019 |

With the range limit at the same U and density: the first three lines in the box gave -0.910; larger boxes for the small operators brought 0.025, and the bond
operators 0.004 (energies of the search, not proved).

A certificate that may use every separation of one- and two-fermion operators, but holds on one cell of 8 by 8 sites only, gains just 0.010 over the universal
one (below). So transfer to all cells costs little; what is missing is larger operators.

## Checks

- `check_exact.py`: Gram entries, equalities and energy against exact ground states of the tilted 8-site cell, for four cases (4+4; 3+3 with t' = -0.2; 3+3 and 2+2
  with an antiperiodic direction). 1768 random entries agree to 3.9e-14.
- `check_small.py`: certificates with boxes of 3 by 3 sites against exact energies of cells with 9 to 16 sites, among them rectangles and antiperiodic
  directions, at other densities than the search. In 11 of 14 cases the floor lies below the exact energy, by 0.13 to 0.59, so this test is loose. The last
  three (4x4, 4x4 antiperiodic and 3x3 at U = 4, t' = -0.3) were cut off by the time limit and are not compared.
- `replay.py`: no floor lies above a best known energy.
- During the work: every operator is the lowest component of its multiplet, the bond operators span the full algebra of two sites (ranks), and the
  adjoint, projection and symmetry of the block code were tested on random input.

## What failed

- **The 8 by 8 cell with 28+28 electrons at U = 8 is not improved.** A certificate for this cell alone (all separations for one- and two-fermion operators,
  boxes of 4 for the larger ones) reaches -0.880789, the universal one -0.890577; the registered floor is -0.841468, the best energy -0.7532. The other 8 by 8 cells
  with floors of this quality are not improved either. This set of operators is probably too small for them.
- 14 cells keep their old floors, all of them P cells of 8 by 8 sites or fewer.
- Certificates polished only on the 10 by 10 grid of the search were not positive between its momenta and gave nothing on other cells.
- A longer search brings little: at U = 8, n = 0.875 a second search from the same matrices moved the floor from -0.892095 to -0.890577. The energy of the
  moments stood at -0.881 there, so up to 0.01 may be left, but asking the last step for -0.887 did not converge in 20 steps.
- No visible gain on 4 by 4: c'c'cc on diagonals, and the ground-state conditions <O' [H, O]> >= 0 for c'c (short runs).
- Averaging over spin flips only, with S_z = 0, gave 0.003 more with P, Q, G on 4 by 4, and larger matrices. Not used.

## Left out

Cells with open edges and square_36_P_12_4 are not computed, as asked. square_36_P_24_4 is left out as well: on this bipartite cell with t' = 0 it is the
particle-hole image of square_36_P_12_4, E(24, 24) = E(12, 12) + 4/3 per site at U = 4, so a floor for one is a floor for the other.

## What is not checked

- The expansion tables have no second, independent implementation. The exact comparison covers random entries whose sites stay distinct on 8 sites.
- The comparison with 10 sites was never finished.
- The arithmetic is double precision with stated error bounds, not exact.
- The sign of t' (t2 in the registry) was inferred: at n = 0.875 the best known energies and the old floors are both lower for t' > 0, as with -t' here. It was not
  read from the registry's code.

## Replay

    python3 replay.py            proves all floors again from certificates/ and writes floors.csv (about 3 minutes)
    python3 check_exact.py       compares with exact ground states of 8 sites (about 1 minute)
    python3 check_small.py       searches a small certificate and compares its floors with exact energies (about 4 minutes)
    python3 certify.py NAME '{"U": 8, "density": 0.875}'     searches a new certificate
