# Attempt to break the two square-lattice certificates (referee E)

2026-12-24 23:27 to 2026-12-25 00:55 UTC. Copies of the code under test: /tmp/breakE/range (square-range), /tmp/breakE/sq8 (/tmp/newsq2 as of 23:31).

## Verdict

**(1) square-range: SOUND, one table row must be re-rounded.** May be registered: both floors for all cells and the infinite lattice (J2 = 1/2: -0.5152214,
11/20: -0.5073493, line 0.52: -0.5120726) and every row of the table except 14 x 14, J2 = 0.48.
That row says -0.5173475; proved is -0.5173475016, so it must read **-0.5173476**. Cause: the old 14 x 14 floor at J2 = 1/2 was used as -0.5088591,
but the proof gave -0.508859127 (`replay/squares.log`): seven digits rounded up. The rows 0.44, 0.45, 0.46 survive with the correct value.

**(2) stronger operator set on 8 x 8: SOUND.** May be registered: J2 = 1/2 -0.506565388, 3/5 -0.498400185, 0 -0.676490132, 13/20 -0.511450257
(double precision with an allowance, not exact arithmetic; my 80-bit recomputation agrees with the author's numbers to 2e-13).

## Flaws

1. The row above (wrong by 1.6e-9, but not proved as printed).
2. REPORT.md of square-range, step 1 averages the ground state over the point group. A rectangle (14 x 16) has no quarter turn. The claim still holds: take the mean of the
   state and its turned image on the 16 x 14 cell; both have the same energy, all conditions are linear, and Z(k) >= 0 holds at every real k. Should be said in the proof.
   For a single J2_* certificate (positive only at the momenta of square cells) this argument is not available, and nothing is claimed there.
3. Nothing else found that changes a number. Not an error: the floors for open cells also give 8 x 8 open, J2 = 1/2: -0.5101171 (from 16 x 16), missing in the table.

Files tested (md5): J2_1-2 ae94624f, J2_11-20 2ded7eef, J2_3-5 bb9ebfbb, every_1-2 19ea2647, every_11-20 1b28878d; square8_1-2 8654b39a, 3-5 7c329cfe, 0-1 c508dbe5, 13-20 902d6502.
Code and certificates of square-range were still the same at 00:33 UTC. Outputs of all runs: `runs.log`.

## Own programs

- `mine.cpp`: own Pauli algebra (strings X^x Z^z), commutator and canonical form of matchings on the real A x B torus. Mode "moments" gives the floor
  -R_0 - sum |R_m| most_m; mode "states" evaluates both sides directly, string by string, on explicit states averaged over the space group.
- `export1.py`, `export2.py`: take data only (operators, class map, integers, lifts; for (2) Z, W, momentum labels, multipliers of the original equalities).
- `spectrum.py`: own positivity on cells, at random momenta, and for all momenta. `states.py`: explicit states. `table.py`: the result table.
  `small_facts.py`: the general inequalities. `small.py`: the stronger set on cells with known exact energy.

## (1) Tests

**Floors recomputed** on the real tori, before rounding (the author's exact values in the second column):

| certificate | author | mine |
|---|---|---|
| every_1-2 | -0.515221358488560 | 16x16, 26x26 the same; 14x14 ...481284, 14x16 ...484922, 15x15 ...480375, 18x18 ...488105 |
| every_11-20 | -0.507349254899495 | 26x26 the same; 14x14, 14x16, 15x15, 16x16, 18x18 at most 2e-13 higher |
| J2_1-2 on 14, 16, 18 | -0.510117012933733 | 16x16, 26x26 the same; 14x14 ...926457, 18x18 ...933279 |
| J2_1-2 on 20 / 24 | -0.510117134886059 / -0.511187821558678 | the same |
| J2_11-20 on 14, 16, 18 | -0.503950319325833 | 26x26 the same; 14x14 ...325492, 16x16 and 18x18 ...325810 |
| J2_3-5 on 14, 16, 18 | -0.509157478098291 | 18x18, 26x26 the same; 14x14 ...094653 |
| J2_3-5 on 20 / 24 | -0.509157720382495 / -0.509423861901701 | the same |

On small cells moments at distance s and L - s coincide. Merging terms can only lower sum |R_m|, so the plane (26 x 26) is the worst case.

**Direct test on explicit states**, no matching formula involved: S = sum tr Z(k)G(k) + stationarity, evaluated string by string; largest |S - E/N - sum R y|:
14 x 14 (J2_1-2; columnar dimers, plaquettes, long-range dimers, long-range 4-, 6- and 8-spin mixtures) 1e-12;
14 x 16 (every_1-2; random 2 x 4 clusters, long-range 8-spin clusters, plaquettes) 1e-12;
16 x 16 (J2_11-20; random 2 x 4 clusters, long-range 8-spin clusters) 6e-15;
18 x 18 (every_1-2; exact 2 x 3 patches, long-range 6-spin clusters) 1e-12. The allowance for four pairs is 5e-8 or less.
E/N of the dimer and plaquette states is -3/8 and -7/16, as it must be.

**Positivity.** Own matrices M(k) from the same integers and lifts. Cells 14, 16, 18, 20, 24 for J2_1-2 and J2_3-5, cells 14, 16, 18 for J2_11-20, every momentum:
least eigenvalue 2.0e-11 (rounding is about 1e-15), at k = 0 with the identity at least 4.3e-10 in the block that contains it.
All momenta, both `every_*`: curvature bound D recomputed on a finer grid (64 and 160 points per direction instead of 48 and 128), then M(k) - h^2/4 D > 0 at all
20301, 180901, 180901 and 2003001 grid points: no failure. At random real momenta (1500 for the large block, 30000 for each small one) and
after descending from the lowest ones the least eigenvalues stay positive: `every_1-2` 3.0e-6, 3.0e-7, 2.4e-6, 2.0e-11, `every_11-20` 4.2e-6, 8.2e-8, 1.7e-6 (fourth block: grid only).
(2.0e-11 is the lift of operators that carry no weight; the four live ones of the ground-state block stay above 8e-7 on the grid.)

**Does the test see errors?** One entry changed by 1 %: J2_1-2 on 14 x 14 floor 2.3e-6 lower and 4e-8 instead of 1e-12 on the plaquette state; 8 x 8, J2 = 1/2 floor 2.2e-6 lower;
two entries of the ground-state block (a neighbour pair with itself and with its translate) 2.1e-3 and 4.7e-4 lower.
Some spoiled entries changed nothing, and rightly: their mean is zero by symmetry (a spin with a far pair S_a x S_b is odd under time reversal; the double commutator of two far pairs vanishes).

## (1) By hand

| Point | Finding |
|---|---|
| Entries dropped as "far" | No assumption on them. G is the Gram matrix of a real state, so it is positive with all its entries; Z has zeros there, so they never appear. No moment has to be free. |
| Sum over momenta | (1/N) sum_k tr Z(k)G(k) = sum over the stored r of Z(r) G(r mod L): every stored r meets exactly one translation of the cell, no condition on L |
| Side exactly 14 | Products that carry weight are at most 11 sites wide, 9 with the commutator (counted from the integers; "14" counts unused entries). Sites stay distinct, no extra bond, no second path. |
| Storage torus 22 | It cannot tell a separation s from 22 - s, so products from 13 sites on (separations 12 and 10) could be confused. Those that carry weight have 11; 26 x 26 gives the same integers |
| k = 0 with means | The factors N and sqrt(N) cancel: positivity of [[x00, x0], [x0, Z(0)]] does not depend on the cell |
| Odd cells, degenerate levels | State = projector / dimension: invariant under all symmetries and time reversal also for odd N |
| Moment bounds | Least nonzero eigenvalue 30, so 27.67 < 28; row sums of the pseudo-inverse even give 13.2 |
| All real k | p >= bilinear interpolation - h^2/8 (max p_xx + max p_yy); Ehlich-Zeller for frequencies up to 6.5 with grid step h: 1/cos^2(6.5 h/2). Both re-derived and tested (`small_facts.py`). Diagonal D is the same for images, so M_yy <= D too |
| Open cells | 4 E_open(L) + 0 >= E_periodic(2L): averaged patches have <S> = 0, so <S_a.S_b> = 0 across the seams for either sign of J. Also for odd patches |
| Lines | E0 is concave in J2 for a fixed cell. Both ends must be proved numbers, see flaw 1. The old end -0.551301 at J2 = 0.4 was proved on 14, 16 and 18 (`replay/magnets.log`) |

## (2) Tests

| J2 | author's floor | author before the allowance | mine before the allowance |
|---|---|---|---|
| 1/2 | -0.506565388 | -0.506565174290 | -0.506565174290 |
| 3/5 | -0.498400185 | -0.498400153535 | -0.498400153535 |
| 0 | -0.676490132 | -0.676490113489 | -0.676490113489 |
| 13/20 | -0.511450257 | -0.511449951492 | -0.511449951492 |

- Replay from the stored files in a copy: the four numbers above, rounded down correctly.
- Explicit states on the real 8 x 8 torus, all four couplings (plaquettes; random 8-spin mixtures on 2 x 4 clusters or, for J2 = 1/2, on sites scattered over the cell, and long-range dimers):
  S - E/N - sum R y at most 2e-16.
- Z in the original operator basis: least eigenvalue 1e-12 in all blocks and momenta, star weights add up to 64.
- `reduce.py`: the proof is made on the original problem (`restore` puts back A, B, c, bounds and maps the multipliers). My recomputation uses only original operators, so this is confirmed.
- `touch` factor 4: enough, the ground-state block holds operators of at most three sites. Rounding term: actual error 2e-13, allowance 4e-9 to 8e-9.
- pack/unpack: largest stored entry 1.51, so the old 32-bit format (limit 2) lost nothing in these four files. A lost entry would ruin a floor, never make it too high.
- Small cells with the same code (short searches): 4 x 4 J2 = 0, 1/2, 3/5: floors -0.702282, -0.529140, -0.526722 below the exact -0.701780, -0.528620, -0.525896;
  6 x 6 J2 = 1/2: -0.669 (search far too short) below -0.503810.

## Against known energies (`table.py`, `open_exact.py`)

All 26 rows of the table lie below the benchmark's best energies, 25 are rounded down correctly, one is not (flaw 1). The 8 x 8 floors lie below -0.4989634 (1/2), -0.481606 (3/5),
-0.498312 (13/20) and the Monte Carlo value -0.673487 (J2 = 0, from memory). Six open patches from 2 x 2 to 3 x 6 (exact, J2 = 1/2 and 11/20): 0.04 or more above the floor for open cells.

## Not tested

- The old 14 x 14 floor -0.508859127 (J2 = 1/2) and -0.551301 (J2 = 0.4) behind the lines were read from logs, not proved again. With my own check of J2_1-2 as the end at 1/2 the 14 x 14 lines
  would be those of 16 x 16.
- The searches, `fold.cpp`, `solve.py`: not needed for the proof. Other files in /tmp/newsq2/certificates (11/20, 7/10, 10 x 10): not looked at.
- Everything here is floating point with margins far above rounding (80-bit sums; integers exact up to 2^64), not interval arithmetic. One machine, one compiler, one BLAS.
- (2) repeats a least-squares repair at every replay, so the ninth digit may move on another machine. Registering eight digits, rounded down, avoids that.
