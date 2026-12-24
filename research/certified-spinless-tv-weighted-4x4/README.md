# Weighted spinless nearest-neighbor t–V finite-lattice lower bounds

Original December 24 2026 CPU-only research. These are **rigorous finite-system lower bounds**, not variational upper energies, ground-state values, or accepted QMBL scores. The target rows have stochastic or DMRG upper comparators. Metadata is pinned to the earlier independent audit's official QMBL tree `8f93cdc52874c5da118c520485f6ce9b5d2eda16`; `metadata_snapshot.json` and `prior_bounds.csv` are copied unchanged from that audit. No external source code is included.

## Results (energy per site, t=1)

| Official instance | Previous exact lower | 4×3 new historical lower | Best 4×4 certified lower | Verified variational comparator total | Gap closed vs previous |
|---|---:|---:|---:|---:|---:|
| tV/square_64_P_32_1 | −0.626429699653 | −0.597176851850 | −2541499086547/4800000000000 = −0.529478976364 | −29.38006427648373 | 57.93% |
| tV/square_64_P_32_2 | −0.461666666667 | −0.363749117647 | −1603097/4800000 = −0.333978541667 | −18.633949712984474 | 74.89% |
| tV/square_64_P_32_4 | −0.269513888889 | −0.193608235294 | −71337/400000 = −0.1783425 | −10.248601642408376 | 83.35% |

The last CT-QMC reference is explicitly unverified, so compare with the verified DMRG variational entry rather than claiming the CT-QMC value as truth. The CSV includes exact totals (multiply by 64), prior totals, provenance, the array of exact particle-sector floors, maximum projected dimension, and positive Gram residuals. These lower floors do not establish an actual phase transition or true energy gap.

## Proof

Use ordinary 8×8 periodic square spinless CAR hopping, fixed Nf=32, and H=−Σ_edges(c†_i c_j+c†_j c_i)+VΣ_edges n_i n_j. No Pauli factor of four. Center density via z_i=2n_i−1: exactly H=K+V/4 Σ_edges z_i z_j + VS/2 at half filling S=64.

Take an open X×Y patch, integer scale q=100000, Q=(X−1)Y+X(Y−1), and integer weights from the JSON files. Local integer operator A has hopping coefficients −4w (actual CAR sign) and diagonal z_i z_j coefficients d. Each patch and its 90-degree rotation are translated to all S origins. The verifier counts every actual global pair, including non-nearest-neighbor density gauge pairs, and requires that the sum of weighted hopping pairs is exactly Q alpha on each of 128 physical NN bonds and zero otherwise; diagonal pair sum exactly QVq on every NN edge and zero otherwise. Each patch embedding is injective. Thus Σ A_trans/(4qQ)= (alpha/q)K + V/4 Σ_edges zz. The unused K fraction is nonnegative and uses separate exact free kinetic floor K0 from 8×8 Fourier energies, enclosing sqrt(1/2) between 707106/10^6 and 707107/10^6 by squaring those rationals. Sorting single-particle lower endpoints and summing occupied Nf=32 modes is a lower bound on the exact kinetic ground energy. No assumption of closed-shell at 32.

All local particle sectors are covered: by bipartite particle-hole canonical transformation c_i→(−1)^{x+y}c_i†, centered diagonal pair terms and real NN hopping are invariant; hence sector n and XY−n spectra agree. For n≤XY/2 the code builds the full integer sparse Fock matrix with sequential CAR annihilation/creation signs, not hard-core boson signs. Signed x/y reflections act as commuting involutions; verify full sparse commutation and signed mapping compositions. Each simultaneous ± parity subspace is spanned by integer ±1 disjoint-support orbit columns P; verify PᵀP=diag(orbit sizes) and the sum of parity dimensions equals the full sector dimension. Thus positivity of Pᵀ(A−bI)P in all parity blocks proves the local operator inequality on the full Fock space. At 4×4 the largest full sector has 12,870 states; largest projected block 3,270.

For each projected matrix M, a floating Cholesky only proposes a rounded integer Gram factor R. Exact nonnegative row-square sums are checked in integer chunks; their maximum <2^53 proves each binary64 Gram dot product is exact by Cauchy–Schwarz on every partial sum, independent of accumulation ordering. Exact integer residual D=M*scale²−RRᵀ has strictly positive diagonal dominance and symmetry, establishing M≽0. Guard all integer operations against overflow. Verification retains the strict positive residual margins, never accepts a floating eigenvalue as a proof.

If B=min over all sector lower b, each translated local operator is ≥B. Consequently E/site ≥ B/(2qQ)+(1−alpha/q)K0/site+V/2. All three 4×4 final floors improve the 4×3 historical versions and previous 3×3 audit.

## Replay

Python 3 with NumPy and SciPy; one CPU thread:
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u verify.py replay
```
Fixed replay uses each row's frozen exact sector B, not new numerical eigenvalue estimates. Alternatively original discovery/check pipeline:
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u optimize.py 4 3 1 2 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u optimize.py 4 4 1 2 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u verify.py witness_4x3_*json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u verify.py witness_4x4_*json
```
Discovery optimizes mirrored NN hopping and density weights separately, plus zero-sum longer-range density gauges and kinetic split alpha. All printed numerical optimization values are guesses only; eigensolver initial vector/degenerate sector effects can bias those estimates (notably uniform V=2 4×4), so do not treat optimization logs as proofs. Failed integer certificates from too-small residual reserve / conservative norm guards are retained; no lower result claimed from any failed test. Final exact certificate uses reserve, adaptive integer scale and chunked squared-norm guards. The fixed-mode replay was started but interrupted voluntarily to avoid duplicating root's concurrent normal verification; root can finish replay independently.

Do not overwrite archived CSVs when running discovery; use a scratch copy. Parent independently checks before indexing; this package has made no public leaderboard submission.
