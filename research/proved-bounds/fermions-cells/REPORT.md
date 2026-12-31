# Hubbard floors with a wider range, and one certificate per small cell

Proved lower bounds on E0/V of the Hubbard model H = -sum (c'c + h.c.) - t' sum_diagonal (c'c + h.c.) + U sum n_up n_down with fixed N_up, N_down.
The proof is that of `../fermions/REPORT.md` and `../fermions-wide/REPORT.md` (read these first). Operators: those that remove an electron, dressed by up to two
electron-hole pairs. The five-electron operators on three sites are the choice of detochenko (Left to Solve, contribution 346726), whose floor for the 8 by 8 cell also showed that matrix elements at large distance matter;
code, search and certificates are our own.

## What is new

1. **Only two positive matrices**, h: <O_i' O_j> and h+: <O_i O_j'> for the operators O that remove an electron (212 operators in the "n" certificates, 384 in the "w" ones, up to 462 for one cell).
   The others (pairs, particle-hole operators) gave less than 0.001 and are left out.
2. **Range.** Certificates for all cells keep matrix elements whose sites fit into a box of 6 to 11 sites on a side instead of 5 (`n9` = 212 operators, box 9 by 9). They hold on every periodic or antiperiodic cell with both sides at least as long as the box, at every density.
3. **One certificate per small cell** (`cell.py`, `cellproof.py`, names P4x8_14_8 = cell, electrons of each spin, U). It keeps matrix elements at all distances on the torus and holds for this torus and this number of electrons N only.
   New equalities, "number rows": for an operator product A = O_i' that ends the string so that c_0 acts on the state first, sum_x <A n_x c_0> = (N - 1) <A c_0>, and in the block of O_i O_j' sum_x <A n_x c_0'> = N <A c_0'>, used where all their
   moments occur in the matrices. The positive matrices are needed only at the momenta of the torus. `numbers: 3` in the parameters keeps only the number rows with r and the sites of O_i within 3 steps of the origin, which cells above 64 sites need to fit into 15 GB.
   Names ending in r have six more triangles of three sites among the operators. Rectangles have the four point operations that keep the axes, squares all eight.
4. **Search.** What made it converge is a large penalty (rho = 1) and a rescaling of the operators by powers of 2 so that Gram matrices and weights have like size (`balance.py`), done after 80 and 200 steps.
   At most a few hundred steps then suffice. Then a polishing on 48 by 48 momenta (`refine.py`), so that Z(k) is positive there; the momenta of other cells cost a small lift, computed cell by cell (`floors.py`).

The search proves nothing. `proof.py` rebuilds the relaxation from the parameters q, takes the weights z and multipliers lam from the file as arbitrary numbers, and bounds what they prove, with all rounding errors.

## Files

`relax.py` (relaxation), `words.cpp` (moments), `solve.py` (search), `proof.py`, `cellproof.py`, `floors.py` (proof), `cells.py` (floors of all listed cells, `floors.csv`), `family.sh`, `one.sh` (one search from start to end),
`tests/check_cell.py` (matrix elements and equalities against exact ground states of 3 by 3 and 4 by 3 cells).

Replay: `python3 floors.py NAME` proves one certificate on all shapes of cells (1 to 4 minutes), `python3 cells.py` combines them, `./replay.sh 2` does all of it and compares with the stored floors.

## What helped and what did not

| step | effect on E0/V |
|---|---|
| box 5 to 7 | largest single gain; the 5 by 5 box was the main loss |
| box 7 to 9 at U = 8, density 7/8 | -0.82581 to -0.82136 (212 operators) |
| 212 to 384 operators, same cells | -0.82581 to -0.82026 (box 7), -0.82136 to -0.81552 (box 9) |
| weaker coupling | range matters most: box 11 at U = 2 and 4, density 5/6, leaves 1.8% and 3.4% |
| one electron number on one torus | small and weakly coupled cells gain most: 8 by 8 at U = 4 within 0.6 to 1.1% for closed or nearly closed shells |
| one torus, 8 by 8, 28 + 28 electrons, U = 8 | -0.80486, weaker than the floor of Left to Solve 346726 (-0.803511), which stays the best one there |

Failures: a change of basis of the operators by the free Fermi sea ("dress") made each step dearer and gained nothing; without rescaling, searches at rho = 1 stalled 1 to 3% above the value they later reached;
a richer set for the 8 by 8 cell and all cells above 64 sites are limited by memory (4 to 10 GB each), not by time: the 8 by 8 search with 622 operators reached -0.803969 after 600 steps; pair and particle-hole blocks gave less than 0.001.

## Checks

A separate agent attacked the method with its own program (`breaker/README.md`): it multiplies out the sum of squares of a certificate on a torus and compares it with H term by term, and it tests the bounds on exact eigenstates.
`breaker/check.sh NAME` repeats this for one certificate; `breaker/checked.txt` holds the value of every certificate and the constant which that program finds. The program is second to the proof, it does not replace it.

## Which operators are missing at U = 8 (31 December, searches on 4 by 4 with 7 + 7 electrons)

Start: 454 operators, -0.773104; exact -0.74178. Values are of the search, not proved.

| added | operators | floor |
|---|---:|---:|
| `full: 8, five: 8`: c'c'ccc on two sites up to squared distance 8, with full pairs | +16 | -0.76998 |
| `triple: 12`: c'cc on three sites, sum of the squared distances up to 12 | +132 | -0.76930 |
| eight more triangle types: 4,4,8; 4,8,4; 2,5,5; 5,5,2; 4,5,5; 5,5,4; 2,2,8; 2,8,2 | +135 | -0.76966 |
| the first line and `plaquette: [2,2,3]`, five fermions on three sites of a 2 by 2 patch | +160 | not finished, moments at -0.7690 |
| the first line and `plaquette: [2,2,4]`, the same on all four sites | +264 | not finished, moments at -0.7685 |

Each kind gains about 0.003, the patches little beyond the first line. The first line is almost free, so it comes first for the large cells. No set tried so far closes more than an eighth of the gap; operators of seven fermions are untested.

## Where to go on

Finished but not registered, in the project's shared files, folder `proved-bounds/fermions-cells-paused-2026-12-31`: `P12x12_58_4` (search -1.126201, before -1.141490; proof still to run), `P12x12_60_6` (-0.969140751 by `cellproof.py`, before -0.985590; `floors.py` and the second program still to run),
`P8x8_28_8r` (-0.803968564, weaker than the outside -0.803511) and its solver state `P8r1.npz`.

1. Put the first two into `certificates/`, then for each `python3 cellproof.py NAME; python3 floors.py NAME; breaker/check.sh NAME`, `python3 cells.py`, clean clone, registry.
2. 8 by 8 at U = 8 with the 16 operators more (662 in all; stopped before its first stage was over, about 75 minutes): `./one.sh P8x8_28_8b JSON` with the JSON of `P8x8_28_8r` in `jobs.txt` and `"five": 8, "full": 8`.
   Or 300 more steps from the saved state: `P8r1.npz` into `build/`, then `python3 cell.py P8x8_28_8s JSON '[[1.0,300],[0.3,150]]' P8r1`.
3. The large cells: `"five": 8, "full": 8` in the box of 9 (`w9_U8`), and 12 by 12 as a single cell with it.
4. 6 by 16 stops with a memory error in the factorization of the moment equations (3.9 million moments).
