# Original weighted finite-cluster Hubbard lower bounds

Target [Hubbard/square_64_P_28_8](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/Hubbard/square_64_P_28_8.json): 8×8 periodic square, t=1, U/t=8, N_up=N_down=28, density 7/8, no projection. Units t/site. The previous uniform 2×3 exact certificate from this project was -16039/14000 = -1.145642857142857/site.

| Certificate | Rigorous lower energy per site |
|---|---:|
| Prior uniform 2×3 | -16039/14000 = -1.145642857 |
| Weighted 2×3 | -217423/200000 = -1.087115 |
| Weighted 2×4 | -32267/31250 = -1.032544 |

The latter closes 28.82% of the gap between the prior lower bound and the actual listed QMBL best variational value -48.2048/64 = -0.7532/site. The table also has a projected CP-AFQMC point -48.7424 ± 0.0064 total, or -0.7616 ± .0001/site; it is not a strict variational upper bound. Neither point estimate is independently proven here. The strengthened lower energy is -66.082816 total. This is an original improvement of the project's finite lower certificate, NOT a new variational upper energy or leaderboard win; no claim about all third-party rigorous bounds is made.

## Cluster decomposition

Use cluster K = Σ_b w_b T_b + Σ_i U_i n_{i↑} n_{i↓} - Σ_i μ_i(n_{i↑}+n_{i↓}), T_b = nearest-neighbor Hubbard hopping -Σσ(c†_iσ c_jσ+h.c.). Each weight below is a rational numerator in units 1/100000. The local exact inequality K >= c I is checked over every electron count, through the maximal doubly occupied state. SU(2) symmetry means every multiplet has a representative in the minimal nonnegative magnetization sector, 0 for even electron count, +1/2 for odd. Basis contains all up and down configurations independently, including doublons. Spin-separated fermionic order is used: each hop sign is (-1) raised to the number of same-spin occupations strictly between its endpoints.

**2×3**: transverse rung at y=0,2 has w=63682; central rung w=168820; all four longitudinal bonds w=100954. At four outer sites U=308411, μ=49779; at two central sites U=783178, μ=193059. c=-892570. Sum weights=7, sum onsite U=28. Sum translations of 2×3 and 3×2 (128 copies): every global bond weight is 7, every onsite U contribution is 56=7×8, every site's chemical potential sum is 2(4μ_outer+2μ_inner). Exact Counter check ensures these identities. Thus, with N=56, 7H - 2(4μ_outer+2μ_inner)*56 ≥ 128c. Divide by 7×64:
E/site ≥ (2/7)[c+(7/8)(4 μ_outer+2 μ_inner)] = -217423/200000.

**2×4**: end rungs w=54743, inner rungs w=156385; longitudinal end bonds w=81386, center bonds w=126100. Four outer sites U=262738, μ=55482; four inner sites U=737262, μ=154786. c=-1252210. Sum weights=10, sum local U=40. 128 copies of translated 2×4 and rotated 4×2, with every bond weight 10 and onsite U contribution 80=10×8. Each site is in 8 outer and 8 inner positions. Counter check verifies these identities. Thus 10H - 8(μ_outer+μ_inner)*56 ≥ 128c. Divide by 10×64:
E/site ≥ (1/5)[c+(7/2)(μ_outer+μ_inner)] = -32267/31250.

Both constructions transfer to sufficiently large periodic square lattices at the same density by identical embedding coverage, although the result here concerns the exact QMBL finite instance.

## Exact positivity certificates

M = 100000(K-c I) is integer, assembled from sparse exact hopping, doublon and density operators. In 2×3, 13 sectors are tested (max 400×400). In 2×4, the largest unprojected sector is 4,900; to avoid dense giant matrices the code splits it under two independent commuting reflections. A reflection permutes sites and attaches the fermionic sign induced by sorting occupied orbitals separately for each spin. Integer signed permutation matrices are checked to be involutions and to commute with M and one another. For every joint reflection eigenvalue pair (+/-1,+/-1), form integer orbit projection columns (I+ex Rx)(I+ey Ry)|s> divided by their common nonzero magnitude. The code verifies the two eigenvalue equations, positive diagonal and zero off-diagonal column Gram, and that dimensions across the four orthogonal sectors sum to full dimension. Thus all eigenvectors are covered, not just a chosen symmetry sector. All nonempty projected matrices Vᵀ M V are tested.

For each matrix, floating Cholesky generates an integer trial factor R at scale S=2^14. Final test uses the exact residual D = M S² - R Rᵀ (for a symmetry block, M here means the projected matrix). Strict diagonal dominance of symmetric D with positive diagonal proves positivity. The float64 Gram product is used ONLY after exact int64 calculation verifies every squared row norm strictly less than 2^53. Integer products in each dot and every partial sum (or FMA partial sum) have absolute magnitude bounded by that maximum squared row norm by Cauchy–Schwarz; IEEE binary64 can represent all these integers exactly. The output integrality, range, and symmetry are checked. Every int64 operation including residual and row-sum test has an explicit conservative no-overflow bound. Therefore neither the approximate Cholesky nor numerical eigensolve is trusted for positivity.

Original optimization routines are included in each script as optimize(B). SLSQP proposes positive bond/onsite weights, onsite chemical potentials and c using sparse low eigenvalues and gradients. The default checker never calls the optimizer: the certificate verifies fixed rational coefficients. The parameterization is our original extension of the project's earlier uniform cluster bound.

## Reproduction

Use Python with NumPy and SciPy; recommended one BLAS thread:
OPENBLAS_NUM_THREADS=1 python weighted_2x3.py
OPENBLAS_NUM_THREADS=1 python weighted_2x4.py

Both scripts verify exact weighted torus coverage, exact algebraic symmetry/PSD tests and print the exact ground-state lower energy per site. result_*.txt contain the verified sector dimensions, Gram norm bounds and strict integer diagonal-dominance margins.

