# Original stronger finite t-J lower bounds from weighted clusters

Target: QMBL [tJ/square_64_P_h8_J0.4](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/tJ/square_64_P_h8_J0.4.json): 8×8 periodic torus, t=1, J=2/5, 28↑+28↓, density exchange term -J n_i n_j/4, eight holes and no doublons. Energies below are **t/site** (64 sites, not 56 electrons). The previous uniform 2×4 certificate yielded -0.796044/site. 

| Certificate | Lower energy per site | Lower total energy |
|---|---:|---:|
| Uniform 2×4 (earlier) | -0.796044 | -50.946816 |
| Weighted 2×4 | -387143/500000 = -0.774286 | -49.554304 |
| Weighted 3×3 | -121597/160000 = -0.75998125 | -48.6388 |

The last bound is 0.03606275/site tighter. It closes ~27.6% of the gap between the earlier lower bound and the submitted Muse variational energy estimate -0.66554215612 ± 0.000125277136127/site ([QMBL PR #109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109)); that Monte Carlo point estimate is not itself an exact certified upper bound. The official listed variational value is -0.663366742665625/site. We do not claim a new variational score, official acceptance or a ground-state solution.

## Decomposition

For a cluster, let K = Σ_e w_e H_e - Σ_i μ_i n_h(i). Rational coefficients below are all in units of 1/100000. A local lower bound K≥c I is certified in every local hole sector h=0..n. Spin invariance implies every spin multiplet has a representative at the minimum nonnegative magnetization, 0 or +1/2. The local Hamiltonian in that restricted sector is 5K times 100000, an integer symmetric matrix. In a site-major projected fermionic basis, a hop has sign (-1) to the number of occupied sites between its endpoints. The spin-exchange term has diagonal -J/2 and off-diagonal J/2 for unlike spins; it vanishes for equal spins and holes. The cluster basis includes every allowed configuration in the sector.

**2×4**: rung at either end 41741, rung in middle 161501, end longitudinal 75457, central longitudinal 145844. Chemical potential at each of four outer sites -54309 and four inner sites -188561. c=-265708. The sum of the bond weights is 10: 2+2+4+2 bonds with respective weights. Translate the 2×4 and 4×2 clusters around the 8×8 torus. There are 128 copies, every bond weight sums to 10, every site is in 8 outer and 8 inner positions. The explicit Counter check verifies this. Summing inequalities and using h=8,
10 H - 8(μ_outer+μ_inner)*8 ≥ 128 c.
Therefore E_site ≥ (c+(μ_outer+μ_inner)/2)/5 = -387143/500000.

**3×3**: 4 edges incident to central site have weight 180470, 8 perimeter edges weight 59765; total weight 12. Corner μ=-40378, edge μ=-122384, center μ=-363982. c=-329110. Translate square around 8×8 torus (64 copies). Every bond weight sums to 6. Each site is in 4 corner, 4 edge, 1 center positions. The Counter check independently verifies this. Sum:
6H - (4μ_corner+4μ_edge+μ_center)*8 ≥ 64c.
Thus E_site ≥ (c+(4μ_corner+4μ_edge+μ_center)/8)/6 = -121597/160000.

The 3×3 inequality also extends to all large periodic square lattices at the same 1/8 hole density, provided the clusters have distinct sites and identical translation coverage. This is an energy bound and does not imply a phase.

## Exact positivity tests

For each local hole count, find a Cholesky candidate R approximating sqrt(M) times an integer scale S, where M is 500000*(K-cI). This floating step proposes the integer R only. Verify the exact symmetric residual D = M S² - R Rᵀ has **strict positive diagonal dominance**, hence positive definite. Adding the Gram term proves M positive definite, and the operator lower bound follows. For the 2×4 certificate, arbitrary precision Python integers check all entries; for the 3×3 certificate the maximum dimension is 1680. To accelerate the integer Gram product it uses binary64 matrix multiplication **only** under this proven exactness criterion: R has integer entries, exact int64 computations check that every squared row norm is strictly below 2^53 (and first check no int64 overflow); hence every integer product and absolute sum of any subset of products in any Gram dot product is below 2^53 by Cauchy–Schwarz. IEEE binary64 multiplication and addition of such integers are exact, regardless of summation order (fused multiply-add is also exact under the same bound). The output's integrality, range and symmetry are checked again. Reconstruct the residual using int64 after explicit overflow checks, and check integer Gershgorin margins with an additional bound on the row-sum overflow. All physical coefficients and final energy computations are exact rationals; the optimizer and approximate Cholesky have no role in the accepted inequality other than proposing candidate factors.

Original optimizer included in each script as opt(B): SLSQP proposes positive edge weights, chemical potentials and c using the lowest eigenvalue in each hole block, optimized with spectral gradients. It is not called by the default checker and its numerical results are not used as proof. The underlying model and uniform cluster decomposition are standard; original work here is tuning weights and potentials and certifying these specific finite benchmark inequalities.

## Reproduction

Run in Python with NumPy and SciPy (recommended one BLAS thread):
OPENBLAS_NUM_THREADS=1 python weighted_2x4.py
OPENBLAS_NUM_THREADS=1 python weighted_3x3.py

Both scripts perform explicit lattice weight coverage, all hole-block positivity checks, then print the exact lower energy per site. The maximum weighted block sizes are 560 and 1680 respectively. Results logs contain exact positive Gershgorin margins and printed fractions.

