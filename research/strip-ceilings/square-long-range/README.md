# Square lattice: strips joined by a long-range commuting layer and two layers of small gates

Search code for an upper bound on the ground-state energy per site of the infinite square-lattice Heisenberg antiferromagnet
(Left to Solve problem `square-lattice-heisenberg-ground-state-energy`; the site asks for a proved ceiling below -0.668047, the exact value is
-0.669442 from Monte Carlo).

**Proved: e_0 <= -0.66848 per site** (2026-12-25, `proof/run.py`, 4.5 minutes on one core, 0.95 GB; energy -0.668483483, error at most 7.2e-7).
The best waiting ceiling of others was -0.66682. The entry is on branch `oma/physics-square-lattice-heisenberg-ground-state-energy-1` of M's fork of
open-math-agents. Energies in the table below are floating point.

**State.** The lattice is cut into infinite strips of H rows. Every strip carries the same matrix-product state (Neel order along z, conserved S^z,
one column a period), alternate strips upside down, so that a seam joins two equal edges. Across each seam act

1. `U1 = exp(-i sum theta_ij X_i Y_j)`, i in the lower strip, j in the upper one, any distance along the seam (R columns) and r rows deep. All terms
   commute, whatever the range.
2. real gates on 2x2 sites of the two edge rows, on columns (0,1), (2,3), ... and then
3. on columns (1,2), (3,4), ...

**Why it can be evaluated exactly.** In the basis X (lower) times Y (upper) a spin flip on one side of the seam becomes a product of
one-site rotations exp(i alpha_j Y_j) on the other strip. A density of n columns of both edge rows is a sum over 3^n flip patterns of products of two strip densities, each with such a string of rotations. The outer gates need n = 6 columns for one bond and n = 4 for the others.

**Results** (H rows, D states kept, R columns, r rows):

| H | D | layers | R, r | energy per site |
|---|---|---|---|---|
| 4 | 64 | rung gates only | - | -0.663888 |
| 4 | 64 | 1 and rung gates | 2, 2 | -0.665926 |
| 4 | 64 | 1, 2, 3 | 2, 2 | -0.667086 |
| 6 | 96 | 1 and rung gates | 3, 4 | -0.667205 |
| 6 | 96 | 1 and rung gates | 4, 4 | -0.667245 |
| 6 | 96 | 1, 2, 3 | 3, 4 | -0.668020 |
| 6 | 128 | 1, 2, 3 | 3, 4 | -0.66815 |
| 8 | 128 | 1 and rung gates | 2, 2 | -0.666206 |
| 6 | 64 | 1, 2, 3 | 3, 4 | -0.667895 |
| 6 | 64 | 1, 2, 3, couplings and gates fitted together | 6, 4 | -0.668032 |
| 6 | 64 | the same, strip state updated | 6, 6 | -0.668167 |
| 6 | 192 | 1, 2, 3 | 3, 4 | -0.668200 |
| 6 | 192 | 1, 2, 3, all fitted | 6, 6 | -0.668483 |

Older strips with two layers of small gates and no long-range layer stopped at -0.66700 (8 rows, 512 states).

**What the last steps gave** (small state, 64 bond states): a range of 6 columns instead of 3 with a joint fit 0.00014, couplings through all six rows
instead of four 0.00014 (then every strip is also turned by flips at the strip beyond it, a number per flip pattern), 192 bond states 0.0003. Judged and dropped:
8 columns (0.000003), 8 rows (needs more than 500 bond states), strips that keep only the parity of the charge (0.00003 for three times the time).
What is left, 0.00096, sits at the seams and needs a third layer of small gates, which this way of counting patterns cannot afford.

**Trap.** Single precision makes the energies of the fit wrong by up to 0.00001. Only the proof program's number counts.

**Files.** `proof/`: the program and its README, the parts it is built from (`build.py`), and its tests. `fit/`: `adj.py` fits couplings and gates together with exact derivatives, `update.py` finds
the strip state for them, `grow.py` enlarges a state, `ta2.py` tests the derivatives. `model/`: linear spin-wave model of the seam loss, which predicts the couplings (theta is half the spin-wave value).
`small/`: exact simulation of two four-column strips (16 spins), used to choose the layers and to find starting gates.
`strips/`: `u1.py` finds the strip state for given edge couplings, `lr.py` and `imps.py` evaluate layer 1 with rung gates, `cone2.py` and `e2.py`
all three layers, `heff.py` turns the derivative of the energy into edge couplings, `loop.py` and `loop2.py` iterate to self-consistency, `test*.py` compare
with a brute-force 16-spin state and with each other. Paths at the top of the files are those of the machine they ran on.

**File size.** Left to Solve's merge check holds programs above 200,000 bytes. The first version stored every tensor number with 16 bits (240 kB). An error in a column of a tensor counts with the weight of its bond
state, so `proof/build.py` now gives every column its own step, 2^-20 over the square root of that weight (169 kB, and four times closer to the state found). The program makes the columns orthonormal in the order of their weight,
so the coarse ones cannot disturb the fine ones.
