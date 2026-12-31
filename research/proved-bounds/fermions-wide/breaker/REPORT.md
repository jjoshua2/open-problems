# Referee's report: Hubbard floors with five-electron operators on three sites

2026-12-25, 03:03 to 04:00 UTC. Target: `../REPORT.md`, `../certificates`, `../floors.csv` (versions of 02:55, 03:35 and 03:47), `../lines.csv` (03:48). The author's files were not touched; work was done on a copy in `/tmp/fw_ref`.

## Verdict

| Claim | Verdict |
|---|---|
| The six certificates (U, t', n0) = (4, 0, 7/8), (8, 0, 7/8), (8, 0, 1), (8, -0.2, 7/8), (12, 0.25, 7/8), (12, -0.5, 7/8): E0/V >= value + mu (n - n0) **- lifts** on every P and PA cell with sides >= 5, every density, every N_up, N_dn | **SOUND** |
| Three later ones, finished while I was at work: (6, 0, 1), (8, -0.3, 7/8), (10, 0, 7/8) | **SOUND** |
| The same without "- lifts" | **WRONG as a general statement** for (8, 0, 1), (8, -0.2, 7/8), (12, -0.5, 7/8), (10, 0, 7/8): Z(k) is slightly negative at some momenta. The author says so for the first three and pays where cells of the list are hit; no number in the tables is affected. (10, 0, 7/8) is positive on all listed cells, but a 50 x 50 cell would pay 1.1e-3. The other five are positive on a grid of 50 x 50 momenta too, which does not prove it for every cell: **for a cell that is not in the list, evaluate the lifts first** |
| Open cells through tori with twice the open sides; U < 0 by the particle-hole map; lines in (U, t') | **SOUND** |
| Rows of floors.csv with sides >= 5: 155 in the table of 02:55 (four certificates), 158 in the later ones (nine) | **SOUND**: none is above my own value or above a best energy |
| lines.csv: ten cells at U = 12 with a line to an entropy certificate | **SOUND** (see check 6) |
| "75 of 178" (02:55), "94 of 181" (03:37), "91 of 181" (03:48) cells get a better floor | All true for the entropy floors of their time |

`verdict.csv` has one line per cell (189), against the registry of 03:46 and the entropy floors of 03:47. **103 cells: register.**

- 86 with the printed floors of floors.csv, 10 with those of lines.csv (all 91 "yes" rows are among these 96). `replay.py` or `lines.py` and my programs prove them.
- 7 rest on my programs alone (column `proved_by`): the tilted cells square_50_P_21_8 (-0.925565, the worse of the two possible shapes), square_288_P_120_2, _4, _6 (-1.403176, -1.205559, -1.071563), which the author leaves out, and
  square_36_PA_18_8, square_144_P_72_8, square_144_PA_72_8 (-0.578307): with exact operator norms the lift is 0.0025 instead of 0.0038, and only so the floor beats the entropy floor -0.579503.

82 cells: nothing new to register (35 have no new certificate behind their floor, for 24 a better floor exists, 23 have a side of 4). The three trial cells and the particle-hole image square_36_P_24_4 are not evaluated and marked "do not register"; they are in neither table.

## Values

| Certificate (U, t', n0) | Constant, rounded down | Slope mu | Rest of the identity | Least eigenvalue of Z(k) | Shapes of cells with a lift | Largest lift |
|---|---:|---:|---:|---:|---:|---:|
| 4, 0, 7/8 | -1.160457988397 | 1.082413 | 6.5e-13 | > 0 | 0 of 38 | 0 |
| 6, 0, 1 | -0.727496732976 | 2.554150 | 6.6e-13 | > 0 | 0 of 38 | 0 |
| 8, 0, 7/8 | -0.862556297837 | 1.800235 | 7.7e-13 | > 0 | 0 of 38 | 0 |
| 8, 0, 1 | -0.575782580602 | 3.046565 | 7.0e-13 | -1.8e-05 | 24 of 38 | 9.8e-03 |
| 8, -0.2, 7/8 | -0.852140262074 | 1.565593 | 6.3e-13 | -1.9e-06 | 13 of 38 | 2.1e-03 |
| 8, -0.3, 7/8 | -0.859691625913 | 1.511735 | 6.9e-13 | > 0 | 0 of 38 | 0 |
| 10, 0, 7/8 | -0.789553862298 | 2.005763 | 7.0e-13 | > 0 | 0 of 38 | 0 |
| 12, 0.25, 7/8 | -0.782050819225 | 2.562274 | 6.9e-13 | > 0 | 0 of 38 | 0 |
| 12, -0.5, 7/8 | -0.800673241827 | 2.150912 | 7.6e-13 | -7.1e-06 | 18 of 38 | 1.7e-03 |

38 shapes of cells: all of `cells.csv` with sides >= 5, open sides doubled, 288 = (12, 12), (-12, 12), 50 sites as (5, 5), (-5, 5) and as (7, 1), (-1, 7). "> 0": Z(k) - 1e-9 has a Cholesky factor at all of their momenta. On a grid of 50 x 50 momenta (`grid.py`) (10, 0, 7/8) has one star at -5.1e-6, k = 2 pi (9, 9) / 50.

## What was checked

1. **Operator identity, complete, in exact integers** (`identity.py`, `expand.cpp`, `common.py`; `logs/identity_*.log`). Z, beta, lambda are rounded to multiples of 2^-60 (the positivity has room for that), the means are multiples of 2^-12, sums run in
   128-bit integers. All 4,968,589 nonzero entries (i, j, r) of all blocks are multiplied out one by one (no symmetry of Z is assumed), with my own normal ordering, Hamiltonian, commutators, reduction to classes (translations, eight point
   operations, conjugation) and spin average (span of the 1, 2, 5, 14, 42 non-crossing singlet pairings, integer inverse). E_site - certificate leaves the constant of the table above (the author's value is 1.1e-10 to 1.5e-10 lower, his allowance for rounding) and a sum of |coefficients| below 8e-13 over 177,293 moments;
   915 of the 31,957 classes have ten unpaired spins. So keys, spin tables, signs and stationarity rows of `words.cpp` are right wherever the certificates use them. One entry between two triangle operators changed by one part in a million leaves 3e-8.
   Every product lies in a box of 5 x 5 sites, and so does every stationarity operator together with any single bond of H that touches it (largest side 5). So all this holds on cells with sides of exactly 5.
2. **Positivity** (`positive.py`; `logs/positive_*.log`): Z(k) from Z_ij(r), with the row of the identity at k = 0, on all 780 (even) and 828 (odd operators) stars of momenta. Z_ij(r) = Z_ji(-r) holds exactly; the spectra at the eight images of a
   random momentum agree to 5e-15, so the cell turned by 90 degrees is included. Lifts with my own operator norms; the trace bound d * sum_i |O_i - m_i|^2 per site (+ d for the identity) is right for the new operators, because (1/V) sum_k tr G(k) = sum_i <O_i' O_i>.
3. **Both sides of the identity on real cells** (`slater.py`, `correlated.py`; products not normal ordered, no tables, all entries, <[H, X]> included): plane-wave determinants 14+14 on 6 x 6 (six certificates), 29+29 on 8 x 8 PA, 15+8 on 5 x 7 PA
   averaged over spin rotations, and random orbitals 11+11 on 5 x 5 PA averaged over translations (beta and X averaged over the point operations; Z needs no average): energy = certificate to 1e-14 for all nine, with stationarity terms up to 1e-2. The entry changed by
   one part in a million shows as 2e-11 to 4e-10. Exact interacting ground state 2+1 on 5 x 5 PA (U = 12, t' = 0.25; degenerate, spin 1/2): 2e-15 to 6e-13; for the certificate with the same U and t' the stationarity terms vanish (8e-19). All blocks are positive in all states.
4. **The table** (`table.py`): own parser, free energies from hopping matrices, linear program over the points (U, t') of one cell. All 158 printed floors and the ten of lines.csv are reached; mine are higher by up to 1.3e-3 where lifts are paid. Where the author prints a floor that beats the older ones, `floor_to_register` is the printed one, so that his replay proves the same digits.
5. **By hand.** Averaged ground state: the projector on the ground space of the sector, averaged over spin rotations, commutes with H, so <[H, X]> = 0 for every X and its images, with t' or without, N_up = N_dn or not. Cells without the symmetry of
   the square: the state turned by g lives on the turned cell; mean of the eight inequalities; Z(k) is needed on both cells (see 2). Sides below 9: two shifts r may be the same translation; each entry is embedded in its own box, and the
   sum over k gives sum_r Z_r G(r mod L), so nothing is lost. Seams: a sign per site of the box; momenta move by pi / L for odd operators only. Open cells: product of copies in the sector (N_up, N_dn), hops between copies have mean 0, E_open / V >= E_torus / (copies V).
   U < 0: E(-u; N, N) = E(u; N, V - N) - u N uses the floor at density 1 in a polarised sector; the certificates allow it.
6. **Entropy certificates in the lines.** At 03:07 the ones with 8 sites were replaced after their referee's report. X, T, mu and the cluster are the refereed ones bit for bit; only the number of steps for the auxiliary matrix L is new (30), and every L
   gives a valid floor. I ran their referee's evaluator (`../../entropy-fermions/breaker/refeval.py`) and let it iterate L further from the earlier one (18 and 16 steps): U12 -2.7300544, U12_tm03 -2.5704645, both above the values that `lines.py` uses (-2.7301333 and -2.5704765, less 1e-5). Logs `logs/entropy_*.log`.
   The new values of U8, U8_tm02 and U8_n1 were not evaluated; here they only decide whether a better floor exists.

## Remarks (none lowers a floor)

- The row of the identity operator is not symmetric under the point operations; remark 4 of the author's proof repairs this correctly.
- mid_U8_n0875 was made with boxes 5, 5, 5, 5, 5 (177,254 moments). The text says that products of two triangle operators stay in 4 x 4; for this certificate they fill 5 x 5.
- A certificate file holds no operators, only the parameters of `relax.build`. If relax.py ever changes their order, the files lose their meaning (floors would drop, not rise). Store the list.
- A better floor for two cells of the table: with the particle-hole map the entropy certificate U8_n1 (refereed value less 1e-5) gives square_256_P_112_-8 >= -4.079716 and square_256_P_128_-8 >= -4.579716, 0.003 above the ones here. Neither folder lists it.

## Not checked

- Eigenvalues and Cholesky factors are double precision (margin 1e-9, rounding below 1e-11); constant and rest of the identity are exact.
- The certificates of `../fermions` in the lines: identity not expanded again (their referee did), only Z(k) on the new shapes of cells. The other entropy certificates: values of their referee's table.
- The search programs, energies of moments, "What failed". They carry no claim. wide_U8_n0875 (-0.866357, worse than the narrow one) was withdrawn by the author and is not judged.
- "Registered now" is /tmp/ri2/CERTIFIED_LOWER_BOUNDS.md of 03:46 UTC; entropy floors are the better of its referee's verdict and `../cells.csv` of 03:47.
- The author's `replay.py` and `lines.py` were not run to the end by me; I compared with the tables they wrote.

## Replay

    ./run_all.sh      works on a copy in /tmp/fw_ref (about 50 minutes on one busy core)
