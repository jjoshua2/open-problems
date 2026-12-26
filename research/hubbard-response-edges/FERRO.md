# The largest prediction miss is a change of symmetry

This is a finite 4×3 torus at six electrons, hopping t = 1 and diagonal hopping t′ = −0.3 in both diagonal directions. Use the 3 up, 3 down sector and on-site repulsion U ≥ 0. The ordinary kinetic gap at the filling edge is .4. The [error forecast](GAP.md) assigns zero initial tied-shell gain. It predicts a two-step error of .00986 per site at U = 13. The measured error is .05034. A different initial spin state solves this example.

## The exact competing state

Set x = 0,…,3 and y = 0,…,2. Take the following six real orbital columns with their one-electron eigenvalues.

| Columns | Eigenvalues |
|---|---:|
| Constant | −2.8 |
| cos(πx/2), sin(πx/2) | −2 each |
| (2, −1, −1) and (0, 1, −1) indexed by y | −1.6 each |
| (−1)ˣ | −1.2 |

Fill all six once with parallel spins, then apply the total spin lowering operator three times. Equivalently, evaluate the 6×6 orbital determinant with rows at the sorted up sites followed by the sorted down sites. A doubly occupied site repeats a row and gives zero. The interaction thus annihilates this state. The hopping preserves its total spin S = 3 and contributes the sum of the six one-particle eigenvalues.

$$
E_{\rm F}=-11.2=-56/5,\qquad E_{\rm F}/12=-14/15 .
$$

This is an eigenvalue for **every** U. In [ferro.py](ferro.py) the 48,400 components can be scaled to integers in {−1,0,1}. The squared norm is 8,640. The script verifies $10T f=-112 f$ and $D f=0$ as integer identities. An explicit state alone gives an upper bound on the ground energy.

## What isolates it from the starting state

Use four commuting symmetries in the order translation by two x sites, reflection x → −x, reflection y → −y and exchange of the two sorted spin lists. Spatial operations include both permutation signs. List exchange is represented by matrix transpose in the product basis. The closed-shell restricted product has signs ++++ because each same-spin spatial sign appears twice. The doublon multiplier and all powers of H preserve those signs. The saturated state is in +---. No number of ordinary Krylov iterations from the restricted parent can reach it.

The [block calculation](blocks.csv) uses the 16 sign combinations. Each basis column has one signed entry per member of a configuration orbit. For a representative, omit the column if a stabilizer has incompatible sign. Otherwise entries follow from the signs of the generators and the chosen character. The columns within a block have disjoint supports. Across blocks they are orthogonal by symmetry. The dimensions sum to 48,400. The integer hopping and interaction commute with all four generators.

| U | Lowest in ++++ | Lowest in +--+ | Lowest in +--- | Global minimum |
|---:|---:|---:|---:|---:|
| 3 | −12.110880 | −11.915056 | −11.637210 | −12.110880 |
| 7 | −11.255391 | −11.425624 | −11.200000 | −11.425624 |
| 13 | −10.715168 | −11.155381 | −11.200000 | −11.200000 |

These are numerical **total** energies. At U = 7 the missed symmetry accounts for about .01419 of the .02021 error per site. At U = 13 it accounts for .04040 of .05034. [Tracking two block minima](ferro_locate.py) places the ++++ versus +--+ crossing near U = 4.80578755 and the +--+ crossing with the saturated state near U = 11.51494703. The first crossing is a numerical comparison of two blocks only.

This is a finite-size example with a particular diagonal hopping and filling. It supports testing competing spin sectors even at a nonzero free gap. It does not imply the same order on the two large stripe cells or a thermodynamic phase transition.
