# Square lattice: strips joined by a long-range commuting layer and two layers of small gates

Search code for an upper bound on the ground-state energy per site of the infinite square-lattice Heisenberg antiferromagnet
(Left to Solve problem `square-lattice-heisenberg-ground-state-energy`; the site asks for a proved ceiling below -0.668047, the exact value is
-0.669442 from Monte Carlo). Energies below are floating point, not proved.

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

Older strips with two layers of small gates and no long-range layer stopped at -0.66700 (8 rows, 512 states).

**Files.** `model/`: linear spin-wave model of the seam loss, which predicts the couplings (theta is half the spin-wave value).
`small/`: exact simulation of two four-column strips (16 spins), used to choose the layers and to find starting gates.
`strips/`: `u1.py` finds the strip state for given edge couplings, `lr.py` and `imps.py` evaluate layer 1 with rung gates, `cone2.py` and `e2.py`
all three layers, `heff.py` turns the derivative of the energy into edge couplings, `loop.py` and `loop2.py` iterate to self-consistency, `test*.py` compare
with a brute-force 16-spin state and with each other. Paths at the top of the files are those of the machine they ran on.
