# When to change spin and when to take another hop

**Finite-cell research, 26 December 2026.** Splitting by the number of doubly occupied sites and keeping the free shell for each spin cut mean error per site by **57.8%** relative to the earlier spin scan at two hops. The three-hop result reduced the original error by **85.3%**. These are richer subspaces and require more work. The largest surprise was an [exact eigenstate that loses to a competitor](RIVAL.md).

[Plan](https://github.com/jjoshua2/open-problems/blob/38f5ffc772b773f1c527a1e2c032a307e475dbe0/research/hubbard-response-edges/BLOCK_DESIGN.md) · [Trial energies frozen before reference solves](https://github.com/jjoshua2/open-problems/blob/e5c8b8ddf2f0a8726f2ab6383d02de9b186ce16e/research/hubbard-response-edges/block_trials.csv) · [Reference solves](block_ed.csv) · [Errors](block_errors.csv) · [Results log](block_check.log)

## Test against 160 new answers

Each of 40 geometries has four couplings, U = 2, 6, 11, 20. None of the geometries is in the previous 273 controls. The reference is a separate random-start Lanczos calculation in the full balanced sector with no trial-vector initialization. It uses the same lattice and hopping convention. Largest reference residual was 3.62 × 10⁻¹¹ in total hopping units. These are numerical references. The 160 rows are related by geometry and are not independent draws.

| Trial | Mean error/site | Median | Largest | Median total rank across spins |
|---|---:|---:|---:|---:|
| One Gutzwiller determinant per spin, two H steps | .005888 | .002229 | .038711 | at most 3 per spin |
| Lowest balanced free shell, two split hops | .004750 | .000879 | .108799 | subset of the two-hop basis |
| All spins, split by doublon count, no hops | .023641 | .015690 | .104771 | 13 |
| All spins, one split hop | .006631 | .003438 | .036567 | 26 |
| All spins, two split hops | **.002486** | .000755 | .024267 | 59 |
| All spins, three split hops | **.000864** | .000175 | .008468 | 135 |

At a threshold of 10⁻⁸ per site the new two-hop basis improved on the older spin scan in 157/160 cases. It contains those old vectors, so the magnitude matters more than the win count. Comparing with the **same** two-hop treatment restricted to the lowest balanced free shell isolates the cost of missing spin sectors. Trying the extra sectors helped 14 times, including a .108799 gain on periodic 4×3 with six electrons, diagonal hopping −.35 and U = 20. The third hop then helped 157/160 times over the all-spin two-hop basis. The spin of the winning approximate trial need not be the exact ground spin.

## Reuse one basis at every U

Let T be kinetic hopping, D the count of doubly occupied sites, P_d the projector onto count d, and H = T + UD. In the sector with spin projection S, fill n+S up and n−S down orbitals in **every** way tied for lowest kinetic energy. Take the null space of spin raising inside this shell in the one-body orbital basis. Its vectors have total spin S. Transform back with determinant minors. This works because hopping, D and each P_d commute with total spin. A hop changes d by at most one.

Start with every P_d applied to these free vectors. At each depth apply T to the new vectors and project onto every reachable d. Retain the independent components orthogonal to previous vectors, within each d. The projected interaction is diagonal with the exact integer d on each column. Only that diagonal changes with U. All coefficients of the trial vectors can readjust at each U. This construction includes any initial Gutzwiller weight exp(−gD) and all the ordered paths of the corresponding depth. Kinetic steps and H steps generate the same space when every intermediate count is resolved. The [earlier path construction](../hubbard-shell-sectors/paths.py) used one terminal count split. This version grows orthogonal blocks with explicit spin selection and reuses them for a coupling sweep.

For the balanced-shell control we keep exactly the spins whose free energy is tied at the balanced minimum. SU(2) symmetry relates each highest-weight vector to its balanced counterpart. A higher free shell of a different spin can still win once U is positive. The small projected ranks do **not** remove the cost of building and storing full Hilbert-space vectors here. There is no large-cell complexity or energy claim.

## Follow-ups after seeing the errors

**Another hop or another shell.** On all 72 of the 3×3 cases, compare a fourth split hop with adding the next distinct kinetic energy at each spin projection before three hops. Include its entire degeneracy, again keeping the raising null space. [Results](next_shell.csv) · [implementation](next_shell.py).

| Start and depth | Mean error/site | Median summed rank | Improved over original three hops |
|---|---:|---:|---:|
| Lowest shell per spin, three | .001277 | 236 | — |
| Add next shell, three | .000993 | 492.5 | 5/72 |
| Lowest shell per spin, four | **.000418** | 566 | **72/72** |

Four hops won the head-to-head 68 to 4, with somewhat larger subspaces. The hardest three-hop case was 3×3 PO, six electrons, t′ = .17, U = 6. An extra shell left its .008468 error unchanged. One more hop reduced it to .000544. At U = 20 on the same geometry the next shell did better, .000298 versus .001631. Use the deeper basis first on these controls. This test does not compare wall time or all possible choices of new orbitals.

**Error estimates.** We held out entire lattice sizes, including all U, boundaries, fillings and diagonal hoppings at that size. These are retrospective fits with just three size folds. A training median of true error divided by variance per site, times the held-out variance per site, got within a factor of two on **141/160** two-hop and **136/160** three-hop cases. The factor comparison floors both values at 10⁻¹⁰. Errors with zero residual stay in the test. [Five scales](block_scale.csv) · [code](block_scale.py).

For three hops, the median variance rule had mean absolute prediction error .000519/site. The geometric mean of the last energy drop and variance per site divided by (U+4), again with a fitted scale, reduced that to .000399 but got only 92/160 within a factor of two. Fitting a free log slope for variance got 131/160, or 132/160 with interaction and last-drop information. Estimating the remaining error in every competing spin and taking the best predicted energy caught the zero-residual mistake, but worsened overall mean absolute prediction error from .000800 to .000828 for the two-column fit. Use the competing-spin forecast to **decide which sector to deepen**, not as a replacement energy. [Grouped fits](block_forecast.py) · [predictions](block_forecast.csv) · [summary](block_forecast.log).

## Reproduce

Keep the [sibling solver](../hubbard-shell-sectors/) in place. Run from this study directory with NumPy 2 and SciPy. The first command regenerates the trial table, the second regenerates the numerical references. Omit `--solve` to score existing files. The integer witness check uses only the Python standard library.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 blocks.py
python3 block_check.py --solve
python3 next_shell.py
python3 block_forecast.py
python3 block_scale.py
python3 rival.py
~~~

The first reference launch interpreted a command-line flag as a module path and stopped before any solves. The driver now supplies the sibling directory. The extra depth-eight stress test on the spin rival failed orthogonality. It is excluded. Depths through six passed on that example, and the exact integer check does not depend on the quality of the orthogonalization.
