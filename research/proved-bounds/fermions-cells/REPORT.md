# Hubbard floors, one certificate per cell and wider range (work in progress, 2026-12-30)

Sums of squares of operators that remove or add one electron, dressed by up to two electron-hole pairs, as in `../fermions-wide`
(the five-electron operators on three sites are detochenko's choice, Left to Solve #346726), with two changes:
one certificate per cell keeps matrix elements at every distance (`cell.py`, `cellproof.py`), and the certificates for all cells keep
them within 7 by 7 sites (`whole.py`, `refine.py`). What made the searches converge: a large penalty (rho = 1) and operators rescaled so
that Gram matrices and weights have like size (`balance.py`), recomputed after the first 80 and 200 steps.
