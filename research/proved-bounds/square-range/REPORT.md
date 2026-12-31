# One certificate for every large square cell (J1-J2 and plain)

Folder `research/proved-bounds/square-range`, 2026-12-24. Energies are per site, H = sum J S_a.S_b, J1 = 1 on edges, J2 on diagonals.

## Result

Floors are rounded down; `logs/replay.log`, `logs/extend_1-2.log` and `logs/extend_11-20.log` hold the replayed numbers.

**One floor for all cells** - the infinite lattice and every periodic cell with both sides 14 or more; by step 8 also every open cell:

| J2 | floor | certificate |
|---|---|---|
| 0.5 | -0.5152214 | `every_1-2.npz` |
| 0.55 | -0.5073493 | `every_11-20.npz` |
| 0.52 | -0.5120726 | line between the two |

**Better floors for single cells:** one certificate per coupling, checked on the momenta of the cells 14, 16, 18, 20 and 24 (`certificates/J2_*.npz`):

| cell | J2 | old floor | new floor | how | best known energy | gap |
|---|---|---|---|---|---|---|
| 14 x 14 | 0.44 | -0.542353 | -0.5343243 | line from 0.4 (old floor) and 0.5 (old floor) | -0.512 | 0.0223242 |
| 14 x 14 | 0.45 | -0.540116 | -0.5300801 | line from 0.4 (old floor) and 0.5 (old floor) | -0.5089899 | 0.0210901 |
| 14 x 14 | 0.46 | -0.537879 | -0.5258359 | line from 0.4 (old floor) and 0.5 (old floor) | -0.5067499 | 0.0190859 |
| 14 x 14 | 0.48 | -0.533405 | -0.5173476 | line from 0.4 (old floor) and 0.5 (old floor) | -0.50159 | 0.0157575 |
| 14 x 14 | 0.55 | -0.523978 | -0.5039504 | certificate | -0.48581 | 0.0181404 |
| 14 x 14 | 0.6 | -0.526311 | -0.5091575 | certificate | -0.47678 | 0.0323775 |
| 16 x 16 | 0.44 | -0.542353 | -0.5348275 | line from 0.4 (old floor) and 0.5 | -0.51188 | 0.0229474 |
| 16 x 16 | 0.45 | -0.540116 | -0.5307091 | line from 0.4 (old floor) and 0.5 | -0.5088627 | 0.0218463 |
| 16 x 16 | 0.46 | -0.537879 | -0.5265907 | line from 0.4 (old floor) and 0.5 | -0.50662 | 0.0199706 |
| 16 x 16 | 0.48 | -0.533405 | -0.5183539 | line from 0.4 (old floor) and 0.5 | -0.50147 | 0.0168838 |
| 16 x 16 | 0.5 | -0.528931 | -0.5101171 | certificate | -0.496914 | 0.0132031 |
| 16 x 16 | 0.52 | -0.5269498 | -0.5076505 | line from 0.5 and 0.55 | ? | ? |
| 16 x 16 | 0.55 | -0.523978 | -0.5039504 | certificate | -0.48565 | 0.0183004 |
| 16 x 16 | 0.6 | -0.526311 | -0.5091575 | certificate | -0.47656 | 0.0325975 |
| 18 x 18 | 0.44 | -0.542353 | -0.5348275 | line from 0.4 (old floor) and 0.5 | -0.51179 | 0.0230374 |
| 18 x 18 | 0.45 | -0.540116 | -0.5307091 | line from 0.4 (old floor) and 0.5 | -0.50874 | 0.0219690 |
| 18 x 18 | 0.46 | -0.537879 | -0.5265907 | line from 0.4 (old floor) and 0.5 | -0.50651 | 0.0200806 |
| 18 x 18 | 0.48 | -0.533405 | -0.5183539 | line from 0.4 (old floor) and 0.5 | -0.50139 | 0.0169638 |
| 18 x 18 | 0.5 | -0.528931 | -0.5101171 | certificate | -0.496513 | 0.0136041 |
| 18 x 18 | 0.55 | -0.523978 | -0.5039504 | certificate | -0.48557 | 0.0183804 |
| 18 x 18 | 0.6 | -0.526311 | -0.5091575 | certificate | -0.47652 | 0.0326375 |
| 20 x 20 | 0.5 | -0.528931 | -0.5101172 | certificate | -0.4967987 | 0.0133185 |
| 10 x 10 open | 0.5 | -0.528931 | -0.5101172 | 20 x 20 periodic | -0.4861 | 0.0240172 |
| 10 x 10 open | 0.6 | -0.526311 | -0.5091578 | 20 x 20 periodic | -0.467524 | 0.0416338 |
| 12 x 12 open | 0.5 | -0.528931 | -0.5111879 | 24 x 24 periodic | -0.486715 | 0.0244729 |
| 12 x 12 open | 0.6 | -0.526311 | -0.5094239 | 24 x 24 periodic | -0.4676241 | 0.0417998 |

- "line" means the straight line between the floors of the same cell at the two couplings (step 7).
- 14 x 14 at J2 = 0.5: the certificate gives -0.5101171, the old floor -0.5088591 (all pairs) is better and stays. The 14 x 14 lines between 0.4 and
  0.5 rest on that old floor.
- J2 = 0.4: no certificate. The search from the J2 = 0.5 state gave -0.5754, 57 more steps did not promise to beat the old floor -0.551301. That
  floor stays and is used for the lines; the registry's own values at 0.44 to 0.48 rest on it too, also for 16 x 16.
- J2 = 0 and the 12 x 12 periodic cell: nothing new, see "What failed".


## The proof

1. **Moments.** Average the ground state over translations, point group, spin rotations and time reversal. (On a rectangle, average its ground state
   with the one of the rectangle turned by 90 degrees; both have the same energy, and the blocks have to be positive on the momenta of both.) Means of products of
   spins are then integer combinations of moments y_m of matchings, with |y_m| <= 1 (up to three pairs) or <= 28 (four pairs);
   see `squares/README.md`. `words.cpp` computes the combinations.
2. **Gram matrices.** For local operators O_i let G_ij(r) = <O_i' T_r O_j>. On a periodic cell G(k) = sum_r e^(ikr) G(r) is positive for
   every momentum k of the cell; at k = 0 also after subtracting the products of means (the identity is one more operator).
   <O' (H - E) O> >= 0 gives a fourth such block (used for O = neighbour and diagonal pairs only).
3. **Limited range.** The certificate uses only entries with |r| <= 6 whose operators are close (sites within squared distance 5), and all
   entries between pairs of sites. An entry that contains a moment found nowhere else must have multiplier zero; `reduce.py` drops
   those. So the certificate is a list of integers x, one per symmetry class of entries, plus multipliers of <[H, A]> = 0.
4. **One identity for all cells.** Energy = sum of x times entries + multipliers times stationarity + remainder is an identity between
   moments. No product that occurs is wider than 14 sites, so it is the same on every cell with sides >= 14 (`Tables.width`):
   distinct sites stay distinct, and each site keeps its bonds. `proof.exact_floor` evaluates it in exact integers;
   the remainder is paid with the largest size of its moments.
5. **Positivity per cell.** (1/N) sum_k tr Z(k) G(k) equals the sum over entries, Z(k) = sum_r Z_r e^(ikr). `proof.positive` shows Z(k) >= 0 for
   every momentum star of the cell by a Cholesky factorisation of Z(k) minus a margin that covers all rounding errors.
   Slightly negative blocks are lifted by d_i >= 0 on the diagonal, which is paid exactly in step 4.
6. **All cells at once.** `proof.everywhere` shows Z(k) >= 0 for all real k. For a fixed vector v the function v'Z(k)v is at least
   its bilinear interpolation from the corners of a square of side h minus h^2/8 (max of its second derivative in x + the same in y).
   `proof.curvature` bounds both by v'Dv with one diagonal D (from a coarse grid, with the inequality of Ehlich and Zeller for
   trigonometric polynomials: the largest value is at most the largest on n points over cos(pi degree / n)). So Z >= h^2/4 D on the
   fine grid (`dense.cpp`, Cholesky) is enough. Then the floor holds on every periodic cell with both sides 14 or more and for the
   infinite lattice. `certify.extend` prepares a certificate for this: it puts the reserve h^2/4 D on the diagonals and restores
   the identity by small changes everywhere.
7. **Couplings in between.** The ground energy of one cell is concave in J2, so the straight line between two proved floors of the same
   cell is a floor.
8. **Open cells.** The product of ground states of open patches is a trial state for a periodic cell tiled by them, and bonds between
   patches have mean zero in it. So an open L x L cell inherits the floor of the 2L x 2L periodic cell.

## Replay

    cd research/proved-bounds/square-range
    python3 replay.py                      # all certificates, some minutes; the integer tables are built first (half a minute, kept in build/)
    python3 replay.py J2_1-2 20            # one certificate on one cell of side 14 or more
    python3 replay.py every_1-2 every      # one certificate at all momenta
    python3 check_exact.py 1/2             # tables against the exact 4 x 4 ground state

New certificates: `python3 certify.py 11/20 from 1/2`, then `python3 certify.py 11/20 extend`.

## Files

- `relax.py` operators, classes of Gram entries, integer tables; `words.cpp` products of spins (unchanged copy of the production code).
- `reduce.py` free entries, fewer variables; `solve.py`, `fold.cpp`, `positive.cpp` the search (untrusted).
- `proof.py`, `dense.cpp` the checker; `certify.py` driver; `replay.py`; `check_exact.py`.

## Checks made

- Exact ground state of 4 x 4 at J2 = 0.5: 60 random Gram entries of each of the first three blocks and 47 of the ground-state block agree with the tables to 2e-13, the energy to
  1e-14 (`logs/check_exact.log`); 51 stationarity equations that fit into the cell hold (`logs/check_exact_equations.log`).
- The complex and the real form of the matrices (`proof.matrices`, `proof.lines`) agree to 8e-14 at random momenta.
- `every_1-2` at random real momenta: all matrices positive, and the second derivatives stay below their bound (at most 0.96 of it).
- Replay of `J2_1-2` on 16 x 16 in an empty copy of the folder (tables and libraries built anew): same floor (`logs/replay_from_nothing.log`).
- Every floor is below the best known energy of its cell.

## What failed

- **J2 = 0.** In the ordered magnet far pairs matter. With pairs up to squared range 10 and groups of four the 16 x 16 value was about -0.6767, with
  pairs up to 25 and no groups of four about -0.6745 and still falling when stopped; the old floor is -0.675845. No certificate; the old floors stay. The
  production set (pairs up to 25 and groups of four) was not tried at J2 = 0.
- **J2 = 0.4** (ordered magnet again): 157 steps from the J2 = 0.5 state left the least eigenvalue at -1e-4 and repairing that costs too much: -0.5754 at best
  against the old -0.551301. The solver's dual value was -0.532, so a longer search should beat the old floor (`logs/search_2-5_more.log`). J2 = 0.44 was
  not started.
- **J2 = 0.6 for all cells.** `certify.py 3/5 extend` gave a value of -0.5147, but the check at all momenta was stopped by the clock while a narrow dip of the
  ground-state block was still negative (`logs/extend_3-5.log`). Not proved, certificate not kept; repeating both commands takes a few minutes.
- **12 x 12 periodic.** The widest product has 14 sites, so the certificates say nothing there; the old floors stay. The same holds for all cells with a side below 14.
- **All momenta by a taper** (multiplying Z_r by a positive-definite window) costs 4.93 / T^2 times the size of Z: far too much.
- **All momenta by a lift alone** would give about -0.523 at J2 = 0.5: the ground-state block dips to -6.6e-5 between the momenta of the four cells, at
  k = 2 pi (0.26, 0), and its operators are dear to lift. `certify.extend` brought this to -0.5152.

## What is unchecked

- `certify.search` was put together from the scripts that made these certificates; its search ran (J2 = 0.4), its last lines (finish, save) have not. The checker does not depend on it.
- There is no second, independent implementation of the checker. Its tables are tested against 4 x 4 sites only, where products wider than 4 sites cannot be seen.
- The bound |y_m| <= 28 for four pairs is taken from `squares/README.md`.
- The searches were stopped by the clock. The solver's own dual values were -0.5080 (0.5), -0.5017 (0.55) and -0.5028 (0.6), so about 0.002, 0.002 and 0.006
  per site are left in this set of operators.
- For short stretches two processes of mine ran at the same time (a test beside the search, about 22:34 to 22:39 and 22:48 to 22:50); otherwise the search was paused.

