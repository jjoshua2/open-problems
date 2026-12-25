# Referee's report: Hubbard floors from sums of squares of fermion operators

2026-12-24 23:27 to 2026-12-25 00:20 UTC. Target: `../REPORT.md`, `../certificates`, `../floors.csv`.

## Verdict

| Claim | Verdict |
|---|---|
| The 12 certificates prove floor(n) = value + mu (n - n0) on every P and PA cell with sides >= 5 (4 for box4), any density, any N_up, N_down | **SOUND** |
| The 159 floors in floors.csv | **SOUND**, all of them; none is above my own value or above a best energy |
| Proof step 5, "Z has the eight symmetries of the square" | **Not exact as written**, repaired below; no floor changes |
| Sign of t' | **Settled**: the author's guess is the benchmark's definition |
| "145 of 159 improved" | True against 22:14 UTC. Against the registry file now: **133**; 12 cells have a better floor by now |

`verdict.csv` lists every cell. The 133 rows marked `register` may be registered. Rows marked `valid, but ...` are correct but would not improve anything.

## The one flaw

Step 5 needs the certificate to be symmetric under the eight point operations, because rectangles and PA cells have states without that symmetry. The Gram weights Z_ij(r) are symmetric by
construction. The row of the identity operator (z[kept+1:], "beta") is not: the solver leaves it asymmetric by up to 5.8e-10. So on such a cell the stated identity misses by up to 3e-10 in my states,
and by at most 4.75e-8 in any state (U8_n0875, the worst).

Repair, without touching a number: let g be a point operation. The state turned by g is a state of the cell turned by g, with the same energy. Add the inequalities for all eight g. Each needs
Z(k) >= 0 on the momenta of the cell and of the cell turned by 90 degrees (checked), and their mean is the averaged identity, which is exact (below). No symmetry of Z or beta is used.
Even the crude way out, subtracting the 4.75e-8, leaves every printed floor valid.

## What was checked, with my own programs

1. **Operator identity, all 12 certificates** (`identity2.py`, `expand2.cpp`; log `logs/identity.log`). E_site minus the certificate is expanded on the infinite lattice by exchanging neighbours, from
   all 827,000 (box4: 704,000) stored Z_ij(r) one by one, with my own Hamiltonian and commutators; spins are reduced with a projector built from [S, c'] and [S, c]. After averaging over the point operations everything
   cancels down to a sum of |coefficients| below 2e-13, and the constant agrees with the author's value to 1e-10. Changing one entry of Z by one part in a million raises the rest from 1e-13 to 1e-8.
   All products and commutators stay inside boxes of 5 (box4: 4) sites, so they keep their algebra on the cells.
2. **Positivity** (`momenta.py`). Z(k), with the identity row at k = 0, at every momentum of all 38 cell shapes and of the turned cells; half-integer momenta for odd operators along the
   antiperiodic side. 11 certificates: least eigenvalue 1.6e-6. U2_n1: down to -7.5e-5 on 11 of 32 shapes; there no printed floor uses it.
3. **All 159 rows** (`floors_check.py`). Own free-electron energies from real-space matrices, own linear program over the proved points of a cell (concave in (U, t'), not decreasing in U), particle-hole map for
   U < 0 with the sector (N, V - N). Every printed floor is below my value, by 4.9e-8 to 1.0e-6: rounded down correctly.
4. **Both sides of the identity on real cells**, products evaluated without normal ordering or tables, stationarity terms <[H, X]> included:
   - Slater determinants (`wick.cpp`, `wick_run.py`, `wick_cases.py`): 6x6 P, 8x8 P and PA, 5x7 PA, 4x6 P, 4x4 PA. Plane waves; spin-polarised ones averaged over rotations, also with V electrons as needed for U < 0; random orbitals averaged over all shifts (5x7 PA, 6x6 P, 4x4 PA).
     Energy and certificate agree to 1e-14 with beta averaged over the point operations, to 3e-10 as stored.
   - Exact interacting states (`ed_test.py`): 4x4 P and PA, 4x5 PA, 5x5 P and PA, 5x6 PA, so also cells exactly as wide as the box; with N_up != N_down, degenerate levels, t' of both signs. Same agreement.
5. **Every row of the expansion tables** (`tables.py`): 55,571 Gram entries for boxes of 5 and 47,510 for boxes of 4, against Wick's theorem in three (two) random symmetric states with polarised spins:
   errors below 5e-15. 159 of the 23,323 moments (144 of 19,270) vanish in these states; their coefficients are covered by item 1 only.
6. **The cases `check_small.py` did not finish** (`small.py`, U = 4, t' = -0.3, box 3). Floor against exact energy: 3x3 3+3: -1.2491 / -1.1475; 4x4 3+3: -1.1189 / -0.8044; 4x4 PA 3+3: -1.1189 / -0.7538. Six more cells, also with
   N_up != N_down, agree with the claim too.
7. **Particle-hole map** checked on 4x4 (`ph.py`): E(-4; 2,2) = E(4; 2,14) - 8 and E(-8; 2,1) = E(8; 2,15) - 16 to 1e-9.
8. **Author's replay** repeated from the stored certificates: floors.csv comes out byte for byte.
9. **Rounding in proof.py** read line by line: phases, sums, Cholesky factorisation, moment coefficients and slope term all carry a bound that is large enough. The bounds cost 2.5e-8 per site.

## Conventions of the benchmark

From the public repositories `quantum-many-body-leaderboard/quantum-many-body-leaderboard` (DATA.md) and `verifier` (MPS_FORMAT.md, instance.py, tests), read 2026-12-24:

- `_t12_<t2>` adds "-t2 sum_<<ij>>s (c'_is c_js + h.c.)" beside "-t1 sum_<ij>s (...)", t1 = 1; "t2 is their t'". This is the H of the report with t' = t2, for both signs.
- H has +U sum n_up n_down, no chemical potential, no U/2 shift. Nf is the number of electrons of each spin. PA: periodic in the first, antiperiodic in the second direction. Energies per site are E / V.
- `conv.py`: sites, boundary, Nf, U, t1 and t2 of all 159 instance files agree with the names (`_t12_<t2>` in the name is t2 in the file).

## Not checked

- Arithmetic is double precision on my side too. The margins (1.6e-6 in the eigenvalues, 4.9e-8 in the printed digits) are far above rounding errors, but this is not an exact-arithmetic proof.
- The operators X behind the six stationarity multipliers were matched to the stored numbers through the author's tables; a wrong match would break the identity.
- The search (`solve.py`, `certify.py`) and the energies in "What failed" and "What each class brought" were not repeated. They carry no claim.
- "Registry now" means /tmp/ri2/CERTIFIED_LOWER_BOUNDS.md at 23:48 UTC.

## Replay

    ./run_all.sh      about 45 minutes on one core, works on a copy in /tmp/brk_c

The first half, up to `floors_check.py` (items 1 to 3, a complete second proof of floors.csv), was run once more from an empty folder with this script and gave the same numbers.
The second half was only run command by command.
