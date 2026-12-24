# Original stronger weighted 3×3 Hubbard lower certificate

Target [Hubbard/square_64_P_28_8](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/Hubbard/square_64_P_28_8.json), t=1, U=8, 28↑+28↓, 64 sites, n=7/8, no extra hopping. Exact lower **−2320639/2400000 = −0.9669329166667 t/site**, total −61.8837066667. Previous weighted 2×4 lower −1.032544; gain +0.0656110833/site closes ~23.49% of the old gap to listed −0.7532/site. No new variational upper score or proof of the ground-state energy.

Use original weighted 3×3 cluster K = Σ_b w_b T_b + Σ_i U_i n_i↑n_i↓ − Σ_i μ_i n_i. T_b includes negative hopping. Fixed rational coefficients (numerators /100000):
- w_center_incident=172124, w_perimeter=63938; four central + eight perimeter total12.
- U_corner=238882, U_edge=572126, U_center=1555968; site-class population 4,4,1 total onsite U=48.
- μ_corner=53544, μ_edge=109636, μ_center=345726.
- c=−1453800/100000.

Translate the cluster around the 8×8 torus (64 copies): exactly each NN bond weight 6, each onsite U weight 48=6×8, each site's chemical potential coverage μ_sum=4 μ_corner+4 μ_edge+μ_center. The integer Counter coverage check verifies all. With electron density ρ, E/site≥(c+μ_sumρ)/6. This applies to any periodic square-lattice size (and PA if local signs gauge away) where all translated sites are distinct and coverage holds, as established by the prior transfer verifier.

Local Hamiltonian exact basis includes all up/down masks (doublons allowed), for each electron number 0..18 in minimum nonnegative S_z (SU(2) spans all multiplets there). Largest raw dimension 15876; never form raw dense matrix. For each sector, integer signed site-permutation matrices Rx,Ry (axis reflections), D (diagonal swap) are checked involutive, commuting with Hamiltonian and RxRy=RyRx, D Rx D=Ry and D Ry D=Rx. The sign comes from permutation inversions within each spin Fock block. Equal Rx/Ry eigenspaces can also split by D eigenvalue, while mixed reflection spaces are conjugate by D; certify one and count both dimensions exactly. For even electron count, additionally use spin species exchange permutation within fixed sector, verified commuting with all and H. For each permitted joint parity, explicitly construct orbit projector columns using integer signed group actions and normalize common nonzero magnitudes; exact tests verify all eigenvalue equations, diagonal positive column Gram, and sum of certified ranks (including conjugate dimension) equals full local dimension. Check all 125 nonempty projected blocks (largest dense dim3960).

M=100000(K-cI) or projected congruence is integer symmetric. Float Cholesky proposes integer R at adaptive scale S=2^14 or smaller. Verify D=M S²−RRᵀ has strictly positive diagonal dominance, proving M positive. Binary64 Gram multiplication exact under row norm bound <2^53: compute squared row norms via checked 256-column integer chunks to avoid overflow; each partial and full integer row square sum guarded. Cauchy–Schwarz bounds every summand and every dot-product partial sum <2^53. Recheck output integrality/range and symmetry; residual & row-sum operations have separate no-overflow guards. Approximate optimizer (SLSQP) used to discover coefficients only; exact proof is independent. One BLAS-thread local replay ~12 seconds.

Files:
- weighted_3x3.py: original checker and discovery optimizer; default runs coverage and exact all-sector PSD.
- result_3x3.txt: exact margins for every sector and bound.
- transfer_3x3.py: reuses pinned previous density-transfer source and metadata, adds this line and reruns geometry/gauge and free-bound checks; writes **only improved Hubbard rows**, no duplicate new entries claimed.
- improvements.csv: exact old and new site bounds, total, instance IDs and comparison energies.

Reproduce in this directory:
OPENBLAS_NUM_THREADS=1 python weighted_3x3.py
python transfer_3x3.py

The latter requires previous qmbl_density_transfer sibling package, whose source/inputs/table SHA256 are checked before use. No external writes made. No claim of globally best known rigorous lower.

