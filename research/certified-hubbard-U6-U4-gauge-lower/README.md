# Doped square Hubbard TDL: SU(2)-scalar density-assisted zero-sum gauges, U6 and exact U4 coupling transfer

Candidate frozen after two exact all-sector replays, independent audit subsequently passed; see AUDIT.md and independent-audit archive. No public edits. Actual model spinful square nearest-neighbor unshifted H=K+U D, K=-sum_nn,σ(c_i†c_j+h.c.), t=1, D=sum_i n_i↑n_i↓, fixed density n=N/V, per-site energy, no chemical term/extra hopping. Valid lower for arbitrary spin sectors at fixed total density. Official raw source at quantum-many-body-leaderboard/quantum-many-body-leaderboard ref 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and fresh default current both exactly matched for all five included raw JSONs. Current before-registry blob d6e90aa1e0d9e6f8704e188b0372a818a53e7046, exact row extract registry_before.txt. Bounds below conservative outward at 10^-9.

| actual U,n | strongest active old lower | new certified candidate | gain | strongest active upper | listed nominal/extrapolated estimate | method |
|---|---:|---:|---:|---:|---:|---:|
|6,.8|−1.199610000|−1.187474806|.012135194|−.8225750616|−.977|direct U6|
|6,.875|−1.090715630|−1.077623566|.013092064|−.7441456635|−.87667|direct U6|
|4,.75|−1.365896840|−1.359891970|.006004870|−1.07803180|−1.1491|coupling concavity|
|4,.8|−1.327433390|−1.319343259|.008090131|−1.03006548|−1.11|coupling concavity|
|4,.875|−1.261597930|−1.254339563|.007258367|−.9470526375|−1.032|coupling concavity|

No new upper, phase or exact ground-state claim. Still large uncertainty to nominal estimates; direct U6 gains close about 3.2–3.8% of prior certified widths (not solved), U4 modest exact transfers. Nominal references cannot serve as certified variational endpoints. Actual metadata source blobs below.

## What is different from prior proof
Earlier high-doped lower used 3x3 shared weighted hopping/onsite/chemical spectra and sector hull, independent exact signed permutation congruence, and exact residual free-band lower. Original user U8 7/8 local certificate had additional translation-zero two-site density, SU2 spin exchange, second-neighbor hopping and pair hopping gauges; it was independently replayed at U8, not optimized at U6. We retained those, introduced 9 additional SU2 scalar gauges (3 displacements times density-assisted hopping, symmetric doublon-density, doublon-doublon) and optimized the common local operator for U6 at n=.8/.875. Fixed-density occupancy mixing via exact lower convex hull remains required, not a fixed local particle count approximation. We credit inherited operators/symmetry verification from research/certified-hubbard-square-tdl-highdoped, local recovered archive SHA fe94619fc42c1ccc28d318a465379fe1ee8d54040388443433778ad4c7426860 raw Git object e7019a80e74548a310c3c734686f93e7fb1c569c. Prior attribution and archived files included; earlier prior doped lower SHA7e74b8b450c8025dfc326559e1b0f621bc3984f422b8da5b39de9b7ffa04be67. No claim standard SU2/local Hamiltonian or convexity methods are novel.

## Exact local operator
Let C=3×3 open square sites i, 4 center-incident and 8 perimeter nn edges. q=200000, p exact integer vector of length28 in proposal_U6.json and certified_U6.json. A physical local H_C (scaled by q) has:
 p0,p1 coefficients on K_ij=-sumσ(c_iσ†c_jσ+h.c.) for center/perimeter bonds;
 p2,p3,p4 on D_i for corner, edge center, central site (counts4,4,1);
 -p5,-p6,-p7 on n_i same classes.

Every unordered pair with absolute sorted displacement d∈{(0,1),(1,1),(0,2)} has an inherited signed orbit weight g_ij:
 d0=(0,1), g=2 central-incident else -1;
 d1=(1,1), g=1 central-incident else -1;
 d2=(0,2), g=-2 if both sites edge centers else +1.
For fixed displacement/orientation translation orbit, weights sum0 across local positions (D4 symmetry; exact full-torus dictionaries checked at 5×5,5×7,8×10). All following are symmetric in i,j except creation sign handled by CAR; g multiplies each.
 - indices8+d: n_i n_j;
 - 11+d: 4 S_i·S_j, diag (n_iup-n_idown)(n_jup-n_jdown), spin-flip coefficient -2 times prefix CAR signs;
 - 14,15 for d1,d2 (not d0): K_ij longer-range hopping;
 - 16+d: pair hopping P_i†P_j+h.c. (P_j=c_jdown c_jup, signed spin-separated representation).
New scalar operators:
 - 19+d: (n_i+n_j-2) K_ij, where total pair charge commutes with K_ij, Hermitian;
 - 22+d: D_i n_j+D_j n_i;
 - 25+d: D_i D_j.
Every term is SU2 invariant (density and doublon local scalars, hopping spin-contracted, P singlet, dot product scalar), number conserving and D4 invariant. Gauges sum exactly zero as operators under translated average, independent of density and even if local occupancy fluctuates. Density-assisted hopping uses exact pre-hop total pair count, which equals post-hop because hopping moves one electron between endpoints. All 9 new coefficients nonzero in final proposal. No nonphysical interactions remain after translation.

Since 4p0+8p1=12 q α, 4p2+4p3+p4=6qU and μ=(4p5+4p6+p7)/(6q), summing H_C(p)/(6q) over all lattice translations gives exactly α K+U D-μN. Each physical bond has correct orbital multiplicity; each site correct onsite and chemical coefficient. Every gauge class separately cancels for each physical pair. Exact check dictionaries and analytical translation identity for sufficiently large tori; boundary terms O(side) only finite-range bounded electron operators, so TDL open/AP/periodic same lower. α=599999/600000 (small residual kinetic), μ exact certified JSON.

## Exact CAR, all sectors and PSD
gauges.py constructs each local integer term sparse matrix by spin-major occupation bitmasks, direct signed prefix parity and exact occupation factors. In all 19 charge sectors, prior19-term U8 coefficients reproduce prior independent sector_coo matrix exactly entrywise, vacuum included via harmless scalar shift. New terms constructed by explicit formulas; Hermitian each matrix exact sparse transpose equality. No sign relaxation. Local SU2 permits one minimal nonnegative Sz sector per charge N=0..18 (each spin multiplet contains Sz=0 for even N or 1/2 for odd). All signed spatial and spin-exchange permutation maps checked commute with actual matrix, exact projection full rank/orbit decomposition including every irrep; one pair mixed x/y reflection parity represents its conjugate under diagonal reflection (dimension doubled exactly). Inherited prior_cluster.reflect_sector verifies all generator equations and sum represented dimensions per N; all125 nonempty projected blocks covered. A fixed spin flip maps equal-spin sectors without relevant global sign in spin-major representation; source prior exact proof preserved. No symmetry assumed as property of actual many-body ground state; only exact symmetry of local operator.

For each charge sector E_N numeric smallest eigenvalue from proposal is untrusted; integer cut c_N=floor(q*proposal)-2500 is merely candidate. For each projected integer congruence A=V^T(H_C-c_N I)V, Cholesky FP only proposes rounded R. Guard finite raw entries/int32 range then cast, check all row squared norms exact int64 chunks <2^53. Cauchy bounds each binary64 Gram product and partial sum by max row squared norm, hence ordinary double precision dot products exact integers (no TF32 or implicit reduced precision; CPU NumPy/BLAS). Check integer Gram and int64 overflow reserves. Residual Z=A S²-RR^T exact integer symmetric, each row strictly positive diagonal dominance (2Z_ii-∑|Z_ij|>0). Thus A positive definite for each block, cut valid on entire SU2 charge sector. 125 blocks all exact, minimum residual190334940, per-block dimensions/scales/margins saved certified_U6.json. Sparse integer coefficient products and all partial sums bounded by ∑|p_i|maxterm+|cut| times local dimension squared <2^63 before projection. Finite Cholesky proposal guard added after first pass; clean second replay byte-identical. Assert checks required, explicit script guard refuses -O. No numeric eigenvalue is accepted as proof, no stochastic estimation.

## Density hull and U4 transfer
In global state with fixed density n, translated local density matrices average to an actual probability distribution over 19 charges with mean9n. For q-scaled c_N exact local floors, LP min ∑w_N c_N/q at this mean achieved on at most two charges; enumerate every pair bracketing 9n. New active chord N=6 and8 for all evaluated densities .75,.8,.875; not assumed prior to check. Physical lower
 L_U6(n) = hull(c/q,9n)/6 + μ n + (1-α) K_min(n)
where K_min is prior exact band lower (spinful NN). Recompute all needed K anchors with directed prior Legendre integral:
 K_min(n)≥μ_K n+2 average min(ε(k)-μ_K,0), ε(k)=-2(cos kx+cos ky).
 Prior exact interval cos via Machin arctan Taylor, midpoint quadrature pure/mixed cells with explicit derivative/Lipschitz error; run floor_K on n=.75,.8,.875 and ensure archived rounded floors below new exact integral. This is independent of chemical weights used in local operator. No U6 actual n=.75 row claimed, but intermediate off-grid lower at that fixed density used for transfer.
 At fixed density e(U) is concave as infimum of affine expectation in U, and limit preserves inequality. Therefore e4(n)≥(1/3)e0(n)+(2/3)e6(n)≥(K_min(n)+2 L_U6(n))/3. All three actual U4 rows improve via this exact coupling transfer. Not direct new U4 local spectra; label separately. U6 n=.8/.875 direct rows only. No phase-separation assumption or energy upper from convexity.

## Numerical screening/negative controls
opt_zero.py 28-term objective (.75 weight on n=.8,.25 n=.875), from earlier zero-sum-free shared U6 best: nonsmooth SLSQP stalled at old value (opt_U6_zero_nonwin.log and proposal_U6_zero_nonwin.json preserved); not mathematical infeasibility. opt.py seeded prior nonzero U8 gauges (scaled onsite/gauge weights for U6 and restored chemical gauge freedom), added 9 new terms. SLSQP bounded max60 with weighted hull and local sparse eigsh on N=4..11; warm starts plus random perturbation, no proof of optimum. Final exact snapped p respects physical sum constraints, recompute all N=0..18; only then exact PSD. Screen logs preserve rejected steps and objective values. All inherited old matrices independently reproduced against previous integer COO for all19 sectors (old_matrix_checks.log). New exact proof uses same single target U6, not brute-forcing larger blocks. No numerical lower or failed optimizer assumption enters final lower. Do not infer each individual new gauge contributes independent gain without ablation; improvement is from joint richer candidate.

## Actual source receipts and replay
Exact raw blobs (fresh live and pinned 8f93cdc... both identical):
 n=.8 U6 235bd4e6aca33eacdd6d8435d2181cf01a770e3e
 n=.875 U6 4520b4df9ded87f89567c4f0548aca5e21b92f45
 n=.75 U4 e3ca36d9f87a49e2493ceccbd6783b397a72a161
 n=.8 U4 faa41160a30145919989238cec8f9f2e5945dc1e
 n=.875 U4 332c4f19df08bfc6a866985df1bf4f0dc6e5518f
Raw source JSON Apache2.0 license included. Current registry same exact strongest two-sided endpoints shown top. Nominal extrapolated references in source raw metadata (LeBlanc/Qin et al), not proof comparator. 
Replay in extracted directory with Python/NumPy/SciPy/SymPy:
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B gauges.py (old all-sector CAR matrix equality)
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B certify.py 6 (exact geometry/kinetic/125 PSD, all density rows; outputs certified_U6.json). 
 Frozen numeric proposal, proof logs with all125 blocks, earlier and guard replays, raw source, comparator, negative screens. Do not rerun optimizer to reproduce certificate; proposal already fixed. No public branch edits.
