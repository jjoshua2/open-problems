# Two-body response on the long cells (8x48, 6x48)

The method and most files are those of N-04 (`research/hubbard-response` on branch `claude-n04-spin-order-sum-20261223`). What is new here:

- `fast2.cpp`: the same numbers as `fast.cpp` (agree to 1e-13 in double precision), two to four times faster on 288 and 384 sites. Compile with `-DFTYPE=float` for training and `-DFTYPE=double` for entries. What makes it faster:
  - rows of electrons that move drop out exactly, because R Q = 0 and R Phi W^-1 = 1, so only their new rows are built;
  - for local energies, sums over rows per site are kept (`keep()`), so a hop adds about 20 rows instead of about 200;
  - Green's function entries and coefficients are stored site by site, so the sum over pairs runs on vectors;
  - `loc.cpp` inverts with LAPACK.
- `ffit2.py`, `fmake.py`: the held-out fit and the fitted state for any stripe period.
- `gdump.py`, `gvar.py`, `gvar2.py`, `groups.cpp.inc` (appended to N-04's `fast.cpp`): test of a response that acts in separate blocks.

Copy these files over N-04's folder and the engine of `../hubbard-backflow`, then build as in N-04's `b.sh`, with `fast2.cpp` compiled to `libf2float.so`.
