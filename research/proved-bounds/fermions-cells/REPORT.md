# Hubbard floors with a wider range, and one certificate per small cell

Proved lower bounds on E0/V of the Hubbard model H = -sum (c'c + h.c.) - t' sum_diagonal (c'c + h.c.) + U sum n_up n_down with fixed N_up, N_down.
The proof is that of `../fermions/REPORT.md` and `../fermions-wide/REPORT.md` (read these first). Operators: those that remove an electron, dressed by up to two
electron-hole pairs. The five-electron operators on three sites are the choice of detochenko (Left to Solve, contribution 346726), whose floor for the 8 by 8 cell also showed that matrix elements at large distance matter;
code, search and certificates are our own.

## What is new

1. **Only two positive matrices**, h: <O_i' O_j> and h+: <O_i O_j'> for the operators O that remove an electron (212 operators in the "n" certificates, 384 in the "w" ones, up to 462 for one cell).
   The others (pairs, particle-hole operators) gave less than 0.001 and are left out.
2. **Range.** Certificates for all cells keep matrix elements whose sites fit into a box of 7 by 7 (or 6 by 6) sites instead of 5 by 5. They hold on every periodic or antiperiodic cell with both sides at least as long as the box, at every density.
3. **One certificate per small cell** (`cell.py`, `cellproof.py`, names P4x8_14_8 = cell, electrons of each spin, U). It keeps matrix elements at all distances on the torus and holds for this torus and this number of electrons N only.
   New equalities, "number rows": for an operator product A = O_i' that ends the string so that c_0 acts on the state first, sum_x <A n_x c_0> = (N - 1) <A c_0>, and in the block of O_i O_j' sum_x <A n_x c_0'> = N <A c_0'>, used where all their
   moments occur in the matrices. The positive matrices are needed only at the momenta of the torus. Rectangles have the four point operations that keep the axes, squares all eight.
4. **Search.** What made it converge is a large penalty (rho = 1) and a rescaling of the operators by powers of 2 so that Gram matrices and weights have like size (`balance.py`), done after 80 and 200 steps.
   Then a polishing on 48 by 48 momenta (`refine.py`), so that Z(k) is positive there; the momenta of other cells cost a small lift, computed cell by cell (`floors.py`).

The search proves nothing. `proof.py` rebuilds the relaxation from the parameters q, takes the weights z and multipliers lam from the file as arbitrary numbers, and bounds what they prove, with all rounding errors.

## Files

`relax.py` (relaxation), `words.cpp` (moments), `solve.py` (search), `proof.py`, `cellproof.py`, `floors.py` (proof), `cells.py` (floors of all listed cells, `floors.csv`), `family.sh`, `one.sh` (one search from start to end),
`tests/check_cell.py` (matrix elements and equalities against exact ground states of 3 by 3 and 4 by 3 cells).

Replay: `python3 floors.py NAME` proves one certificate on all shapes of cells (1 to 4 minutes), `python3 cells.py` combines them.
