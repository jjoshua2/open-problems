# Stronger original finite t-J lower bounds with operator gauges and a 10-site cluster

Target: QMBL [tJ/square_64_P_h8_J0.4](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/tJ/square_64_P_h8_J0.4.json), nearest-neighbor t=1, J=0.4, density exchange term -J n_i n_j/4, no doublons, 28↑+28↓, eight holes. Lower energy per site, not a variational upper or new leaderboard record.

| Certified method | 8×8 lower per site |
|---|---:|
| Earlier weighted 3×3 | -121597/160000 = -0.75998125 |
| 3×3 independent pair gauges | -452057/600000 = -0.7534283333333 |
| 3×3 additional three-site gauges | -3606103/4800000 = -0.7512714583333 |
| Cut-corner 10-site cluster, independent NN components | -1939083/2600000 = **-0.7458011538462** |

The new best improves the old lower bound by 0.014180096/site, closing about 14.7% of the old gap to QMBL's listed variational estimate -0.663366742665625/site. Muse's pending point -0.66554215612 is separate; neither numerical estimate is re-certified as a rigorous upper here.

All versions also transfer to the explicit tilted QMBL t-J 18-/26-site torus geometries, verified by exact lattice quotient enumeration. All are calibration because deterministic ED is already listed there. Max over the three new versions:

| Exact QMBL instance | pair lower | triple lower | 10-site lower (best) |
|---|---:|---:|---:|
| tJ/square_18_P_h2_J0.4 | -4559/6250 | -3928543/5400000 | -117031/162500 |
| tJ/square_26_P_h2_J0.4 | -81704/121875 | -5218303/7800000 | -1388229/2112500 |
| tJ/square_26_P_h4_J0.4 | -783169/975000 | -3122443/3900000 | -3375741/4225000 |
| tJ/square_64_P_h8_J0.4 | -452057/600000 | -3606103/4800000 | -1939083/2600000 |

The local operator K-c I is certified positive for **all local hole count sectors**. Each minimum nonnegative S_z includes a representative of every spin multiplet by SU(2). The basis is site-major projected Fock order; hopping uses the parity of the occupied sites strictly between endpoints, while spin-flip exchange carries its usual spin-basis sign. The three independent bond terms are T=-hopping, A=J S_i·S_j, B=-J n_i n_j/4; integer matrices scale by 10 so hop=±10, spin diagonal ±1, spin exchange 2, density -1. Hole chemical terms are diagonal. Coefficients in scripts are fixed rational integers divided by 100000. SLSQP optimizers propose coefficients only, and sometimes stop at iteration limit; the checked certificate, not the optimizer convergence, determines the lower bound.

## 3×3 pair and triple gauges

Each nearest bond weight component (T, A, B) is optimized separately, with 4 central + 8 peripheral bonds weighted to sum to 12. Every globally translated nearest bond receives exactly 6 of each component; diagonal and straight-distance-two pair coefficients sum to zero **for each actual pair and each operator component**. The pair terms cancel because they were balanced under translations (verified directly). The three-site version uses a spectator hole projector h_k multiplying a NN bond T/A/B on distinct i,j. Collinear and L-shaped geometric motifs are grouped in exact oriented translation classes; within each class balanced coefficients n*(indicator for center involvement) minus count(indicator) sum to zero. In all embeddings, the code checks the weight for each (unordered physical bond, spectator) is zero separately for each operator. The spectator projector commutes with the bond operator, so Hermiticity and spin/particle-number invariance are preserved.

At each physical site, local chemical potentials summed over all cluster placements give μ_sum = 4μ_corner+4μ_edge+μ_center. With hole fraction δ=h/N, the energy per site lower bound is (c+μ_sum δ)/6. Each sector is certified by exact integer Gram residual. The 3×3 largest matrix dimension is 1680.

## Cut-corner 10-site cluster

Coordinates are the 3×4 rectangle minus opposite corners (0,0),(2,3). It has 13 NN edges in seven inversion classes (six classes of two, one of one) and five site classes of two. Independently optimize T/A/B NN weights per class (no extra long-pair/triple terms in this version), enforcing exact sum of the 13 weights =13 for every component. The eight orientations of the patch (swap axes, independent axis reflections) and every translation are enumerated. Every physical NN bond receives exactly 52 of each weighted component, and every physical site receives chemical-potential weight 16Σ_(5 classes) μ_i. The exact affine line is [8c+(16Σμ)δ]/52, with c=-334950/100000 and μ=(-86990,-137452,-47279,-58518,-269044)/100000. Local total-hole sectors cover 0..10 and each has exact PSD. Signed spatial inversion reverses the ten-site ordering and carries the projected Fock sign (-1)^binomial(Ne,2), Ne local electrons. For even Ne also use the global spin-flip permutation. Verify exact permutation involutions, commutation with M and each other, orthogonal integer orbit-projection columns, and sum of projected dimensions equals full block size. This reduces the largest full block 4200 to maximum dense block 2100, with no full giant dense matrix.

## Exact arithmetic

For all three versions M=10*100000*(K-cI), or projected congruence thereof, is an exact integer symmetric matrix. Floating Cholesky proposes an integer R at scale S=2^14 (3×3) or 2^13 (10-site), then exact integer residual D=M S²-RRᵀ is proved strictly positive diagonal dominant. Binary64 multiplication of R Rᵀ is exact here only because conservative integer no-overflow guards and exact squared row norms establish all integer dot-product summands and absolute partial sums <2^53 by Cauchy-Schwarz. Output integrality and symmetry are rechecked before integer conversion; residual and absolute row sums have separate conservative int64 overflow bounds. Hence every local eigenvalue is strictly greater than c independent of floating eigensolver or Cholesky accuracy. Coverage uses modular integer quotient geometry with explicit 8×8 and tilted (3,3),(3,-3) / (5,1),(-1,5) vectors.

Reproduce (NumPy, SciPy, no network, one BLAS thread):
OPENBLAS_NUM_THREADS=1 python pair_dual.py
OPENBLAS_NUM_THREADS=1 python triple_dual.py
OPENBLAS_NUM_THREADS=1 python cut10_dual.py

The result_*.txt files retain the full exact margin tables and rational energy/site. These are original deterministic improvements to the earlier project lower-bound certificates, no claim of first or globally best published bound.

