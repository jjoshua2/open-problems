# Shastry-Sutherland model: upper bound on the end of the dimer phase

H = sum over dimers of S.S + g sum over square bonds of S.S. The product of dimer singlets has energy -3/8 per site for every g. A state of the infinite lattice with a
lower energy at some g proves that the dimer phase has ended there: g_d <= g. Left to Solve problem `shastry-sutherland-dimer-phase-boundary`; its mark is 0.7050, the best
waiting claim we found on 25 December 2026 is 0.6799099 (#324850), numerical estimates are 0.675 to 0.69.

| strips | multiplets on a bond | g of the run | energy per site | error at most | the energy passes -3/8 at |
|---|---|---|---|---|---|
| 6 rows | 320 | 0.6796 | -0.375031 | 5.6e-6 | 0.67956 |
| 8 rows | 360 | 0.6795 | -0.375108 | 4.7e-6 | 0.67932 |
| 8 rows | 400 | 0.6794 | -0.375091 | 4.8e-6 | 0.67925 |
| 8 rows, **the entry: g_d <= 0.6793** | 400 | 0.6793 | -0.375035 | 4.8e-6 | the same |

The entry takes about 6.5 minutes on one core and 1.5 GB of memory.

`proof/` is the Left to Solve entry (`proof/README.md` holds the proof). `parts/` are its pieces, joined by `parts/build.py` with the stored numbers. `tests/` compares
the program with explicit state vectors and with older code: `test_seams.py run.py 3 0` (fitted gates) and `test_seams.py run.py 3 1` (random gates) apply all gates to 24-spin vectors and take under a minute each;
`memtest.py` measures time and memory of a twelve-spin density for a random strip with real block sizes. `separate/` is an attempt to break the proof with separate code (ordinary spin states, own geometry): `densities.py`, `seams.py`,
`whole.py`, `allowances.py`; each says on top how to run it. All of them agree with the proof program, to 14 digits where the energy is compared. `fit/` are the working scripts that found the numbers (with paths of the machine they ran on, and the strip engine `../search/su2.py`).

## The state

Strips of rows with full spin symmetry, in the layout of empty plaquettes (the plaquette phase), and two layers of eight-spin gates across every seam: Q on the right column of one
plaquette pair and the left column of the next, then G on every plaquette pair. 680 parameters each.

## What mattered

1. **The field of the seams as an exact derivative.** The derivative of the seam energy with respect to the densities of the edge rows is an operator on up to twelve spins. `fit/meanfield.py` writes it in the
   basis of spin paths and turns it into a matrix-product operator with total-spin labels, with no fit to products of S.S.
2. **Squeezing that operator** (`fit/squeeze.py`). At every bond its left and right parts are weighted with the state (balanced truncation). About 17 channels do the work of 280, the energy of the state found changes by less than 1e-7 per site,
   and a sweep is 13 times faster. This also makes the stored data small.
3. **Balanced compression of the edge densities in the fits** (`fit/qg.py`, `Edge`). 20 to 60 numbers per pair of columns instead of 256, because directions are weighted by the density and by its environment.
4. The second layer Q. On a ring of 24 spins the first layer alone recovers 76% of the seam energy, four-spin gates in front of it 77%, Q in front of it 85%.
5. In the proof: only half of the blocks of every operator are needed (transposition), all rows of both seams' operators with total spin, products split into exact parts and taken in pieces that fit the cache.

## Traps

* **A compressed basis can be exploited by the fit.** With 16 to 20 numbers per pair of columns, chosen for the current gates, the optimiser lowered the energy by 0.00003 per site that did not exist. A floor that keeps every direction with a
  large density (`floor=1e-3`, about 50 numbers) removed this. Compression by the density alone at 1e-3 is worse still: errors of 0.0002 per site.
* The derivative of a compressed energy is zero outside the compressed space, and the strip then runs into those directions. Leave the side under the derivative uncompressed.
* Strips need about ten sweeps in a new field. After four, the next round looked like it made things worse.
* **A field squeezed too hard stops the loop from improving.** Cut at 1e-3 (17 channels) it is right for the state it was made with, but off by about 6e-5 per site when it compares two states. Rounds of strip and
  gates then drifted up. At 1e-4 (27 to 36 channels) the error is about 1e-6 and the loop settles. The final search is as good in the coarse field, because it starts from there and stops there: three full runs with
  400 multiplets, in three different fields, ended within 1e-5 of each other, and the coarsest field was the fastest.
* The proof program first needed 2.4 GB with 400 multiplets, more than the 2 GB allowed. The peak was not in the strip but in the last contraction between neighbouring blocks, which now runs in pieces.
* `scipy`-style line searches with one L-BFGS iteration a call got stuck; one call with many iterations and a stop by exception works.

## Numbers

Energies per site, strips with open edges at g = 0.68 (no gates), and strips with both layers of gates at g = 0.6792 (floating point, steady field):

| rows | multiplets | strips alone, g = 0.68 | with both layers, g = 0.6792 | passes -3/8 at |
|---|---|---|---|---|
| 6 | 320 | -0.369951 | | 0.67956 |
| 8 | 320 | -0.371285 | -0.374885 | 0.67940 |
| 8 | 360 | | -0.374944 | 0.67930 |
| 8 | 400 | | -0.374978 | 0.67924 |
| 8 | 480 | -0.371477 | | |

Near the transition the energy falls by 0.565 per unit of g, so 1e-5 per site is worth 1.8e-5 in g_d. The next step down would need more multiplets (the search time grows with their third power) or a third layer.

## Twelve-spin gates (31 December 2026, unfinished, no gain so far)

`fit/twelve/`: one layer of twelve-spin gates, two columns and three rows of either strip, in place of the two layers of eight-spin gates (`ss12.py` seam energy, `a1.py`, `a2.py` fits, `lfs.py` strip and gates in turn, `base.py` the old gates on the same strip; they use `kg12.py`, `kg.py` of the two kagome folders). g = 0.6792, floating point:

| strip, 8 rows | two layers of eight spins | one layer of twelve spins |
|---|---|---|
| 320 multiplets cut to 200 without new sweeps | -0.370801 (gates not refitted) | -0.372412 |
| 320 multiplets, adapted to the old gates | -0.374885 | -0.374860 |
| 240 multiplets, adapted to the twelve-spin gates (4 rounds, steady) | not computed | -0.374665 |

The gate block on columns 1, 2 instead of 0, 1 gives only -0.3710 on the cut strip. To pass the best limit of others (0.678451, #417711) the energy at 0.6792 has to be about -0.3754. Six rows are untested: with three rows on either side some bonds touch the gates of two seams, and `Seam12S` stops there. A deep block has no gate between neighbouring pairs of columns, which the second layer Q provides; a layer Q in front of it would need densities of sixteen spins per strip.
