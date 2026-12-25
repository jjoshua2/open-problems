# How the numbers in `../run.py` were found

Nothing here is needed for the proof. Set `KAG_ENT` and `KAG_THREADS` as described in `../../search/README.md`.

1. `overlaps.py` lists all overlaps of the 16-site cluster with its images, up to symmetry: 14 of them with at least 6 sites.
2. `warm.py OUT.pkl "[1,2,3,4]" - 80` searches with the overlaps number 1 to 4: 13 sites with a half turn, the star of 12 sites with a half turn and with a rotation by 120 degrees,
   and 11 sites that a rotation moves elsewhere. Without 11 sites the search converges in about 45 rounds of 9 s on 2 cores; with them, from there, in 20 more.
3. `whole.py STATE.pkl 1.5e-4 X.pkl 12` rounds the operators X_j, finds L for them and evaluates the floor.
4. `../../search/fitL.py X.pkl X.pkl.L FIT.pkl 20 0.1`, then `start.py FIT.pkl 1 3e-3 START.pkl`: the start for L.
5. `assemble.py X.pkl START.pkl RUN.py` puts the numbers into a copy of `../run.py`.

## Which overlaps are worth their storage

| Overlaps | Stored numbers | Floor before rounding |
|---|---:|---:|
| 14 and 13 sites (`../../run.py`) | 761,000 | -0.44594 |
| 13 sites and the star | 145,000 | -0.44636 |
| the same, and the 80,000 largest of the 669,000 numbers on 14 sites | 225,000 | -0.4462 (not converged) |
| **13 sites, the star, and 11 sites (`../run.py`)** | **175,000** | **-0.44603** |
| the same, and nine more overlaps with 9, 7 and 6 sites | 185,000 | -0.4460 (not converged, no visible gain) |

Coarser rounding does not work instead. At steps of 0.0009 the errors raise the top level of -K/T in the spin sectors that hardly occur (12.2 against 11.0), and the
iteration for L then runs away to floors of -0.5 and below.
