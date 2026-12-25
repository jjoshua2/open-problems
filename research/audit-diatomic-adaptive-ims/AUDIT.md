# Independent audit: finite-basis axial diatomics and adaptive molecular continuum IMS

## Scope and conclusion

I independently reviewed the mathematical proof, data, and representative computation in two frozen local archives:

- `qmbl_diatom_rdm.tar.gz`: five unambiguous BSE spherical finite-basis lower certificates (Li2, N2, CO). **HLi is excluded:** its original unpublished custom PySCF hydrogen fallback was not recovered; a conventional aug-cc-pVQZ hydrogen fallback is not proof of the exact reported basis.
- `qmbl_molecular_tree_ims.tar.gz`: 19 large all-electron continuum molecules, tested here for independent source identity and proof validity, with four representative full-spin replays and eight representative active atomic table witnesses.

No mathematical defect was identified within the audited scope. Only the five unambiguous diatomics and the tree results should be described as independently audited here. This is not a formal Lean proof, independent literature-global frontier claim, exact ground-state certificate, or official QMBL acceptance.

## Five finite-basis diatomics

All ten BSE input Git object hashes and five official QMBL hashes were independently fetched at their pinned source commits and matched the archive. The BSE element table actually names valence, diffuse and core-valence components used for each element. The exact solid-harmonic construction was tested via cylindrical Laplacian on all 21 nonzero (l,m) polynomials through l=5; each is homogeneous harmonic. Full spherical basis dimensions match the axial decomposition: QZ 218, 5Z 362 spatial orbitals, with m=0 once and m>0 twice. Angular constants omitted in each contraction change only the column scale, not the span.

The long-range erf(mu*r)/r kernel is Coulomb PSD by its nonnegative Fourier multiplier. Its complement in the Coulomb repulsion is nonnegative pointwise; the signed Gaussian reference is legal because it appears in a PSD norm square, and all actual witness widths satisfy 0<lambda<=mu. The self term N*mu/sqrt(pi), reference pair convolution width, and sign of the reference constant are correct. Gaussian-Laplace reduction gives the implemented radial and axial moments; a separate 50-digit mpmath direct quadrature/analytic spot check validated 32 representative overlap, kinetic and screened/full Coulomb entries for m=0,1,3,5 against both strict interval implementations. This numerical high-precision check is diagnostic, not a substitute for the rigorous interval derivation.

The generalized rowwise eigenvalue proof uses exact dyadic integer congruences, symmetric residual row absolute sums to bound diagonal forms, and sign-correct overlap denominators; the min-max comparison remains valid after sorting. The retained PSD rank-one density fluctuation is compatible with noncommuting one-body terms and its lower increment follows Cauchy-Schwarz plus the true diagonal Pauli excitation gap. Its two angular real sectors are counted separately where appropriate. Actual outward lower endpoints were checked against the final decimal rational claims, rather than assuming floating multiplication for decimal floor is safe.

All five cached exact base spectra and both accepted retained-variance endpoints were independently replayed with `STRICT=1`. This additionally forces rigorous directed Boys evaluation for reference kernel constants. The original `verify.py` unsets STRICT/ALT for exact_eigs.py and retained.py, using a broader fast-series enclosure for these constants: the independent STRICT replay removes dependence on that path and confirms all registered rational endpoints. For final verifier packaging, use STRICT for those stages and exact Fraction flooring of retained decimal outputs. Full cached interval **matrix source regeneration was not repeated** by this audit; it was reported by the original certificate generator. Independent source hashes, analytic derivation, spot checks and cached exact spectral replay were performed.

| Instance | Strict certified rational total Ha | Strict common retained raw lower endpoint if used |
|---|---:|---:|
| Li2-R5.051, aug-cc-pCVQZ | -8895947/500000 = -17.791894 | — |
| N2-R2.068, aug-cc-pCVQZ | -123286423/1000000 | -123.28642217909093 |
| N2-R2.068, aug-cc-pCV5Z | -123291201/1000000 | — |
| CO-R2.173, aug-cc-pCVQZ | -25532059/200000 = -127.660295 | -127.66029415008046 |
| CO-R2.173, aug-cc-pCV5Z | -25532751/200000 = -127.663755 | — |

Reproducibility: extract the original archive, copy the original *_strictmulti.npz / *_altmulti.npz caches or regenerate them with STRICT=1 and ALT=1 separately via replay_multi.py, then run `STRICT=1 OPENBLAS_NUM_THREADS=1 python exact_eigs.py CASE` and, for QZ N2/CO, `STRICT=1 OPENBLAS_NUM_THREADS=1 python retained.py CASE`. The resulting exact_eigs and retained outputs/logs from this audit are copied alongside this report. The finite-basis definition must remain pinned and actual spin sector and source must be externally bound in any general verifier.

## Adaptive nonorthogonal continuum tree IMS

All 19 official molecule Git blob hashes were independently checked at pinned QMBL commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16. The binary-tree squared partition is exact and complete when nonorthogonal directions are used: for each node f with children f chi_L and f chi_R, the cross-gradient term cancels by sum chi grad chi = 0. Summing recursively writes the gradient error as a convex combination, weighted by leaf functions squared, of path penalties. Same-direction strips on each actual path are strictly disjoint with exact endpoints; therefore their maximum is valid, while distinct directions are summed even if nonorthogonal. The maximum across paths then safely bounds the gradient error, with the correct factor of N/2 for kinetic energy -Delta/2. Per-particle product partition exactly sums squared weights to one; assignments preserve same-spin permutations within each region. No spatial electron configuration is excluded.

Every external nucleus differs from a leaf group at an ancestor split. The corresponding halfspace support constraints hold at every point where that leaf is nonzero. For any nonnegative list of valid separating inequalities a_j·(x-R_B)>=g_j>0, b=sum lambda_j a_j, h=sum lambda_j g_j>0, exact Cauchy-Schwarz yields |x-R_B|²>=h²/(b·b). The dual generator's Gram solve is only a proposal; the replay independently re-derives the normals and gaps, validates weights and bounds the distance downward via integer binary search. Every outside nucleus is covered, inside attractions retained once and all nuclear repulsions added once. No assumptions about parallelism or orthogonality between distinct directions are needed for dual constraints.

Regional interacting united-atom lower floors apply to local antisymmetric spin sectors at any local total occupancy; all 123 active witness constants are nonpositive, and radial spectral tail floors are explicitly replicated for omitted orbitals. For a sorted spectrum the prefix sum is discretely convex, so each witness minimizes at balanced local spin counts for fixed total population. Max over witnesses and exact downward flooring preserve the minimizer; with global balanced even N, the odd local occupations can be split equally between up/down. The independent replay nevertheless uses full two-dimensional spin minimization. Every local matrix entry is finite and below 2^55 magnitude; aggregate bounds below 2^59 ensure integer additions safe. The 2^60 sentinel is never retained (zero occupation in the added region gives a finite feasible entry for every state). At the two 116-electron representative cases the largest summed-absolute bound observed was 68,273,649,169,650 (<2^46), far below int64 overflow.

The following representative adaptive, same-cut parallel ablation and single-projection witnesses independently reproduced their exact rational lower values and gains. Prior source ledger line values independently fetched at 1bde98bb7fdd79ba453fd49990e7274294947705 matched the recorded old floors exactly. Exact fractions and source references are included in tree_representative_exact_results.json.

| Instance | N | Total lower Ha | Gain over prior Ha | Geometry gain over same-cut upgraded tables Ha | Dual-only gain Ha |
|---|---:|---:|---:|---:|---:|
| C8H8N4O4-s22n13 | 116 | -8700.736929932302 | 10102.830667990445 | 9889.277261032446 | 227.819221826 |
| C8H8N4O4-s22n5 | 116 | -7040.743553822077 | 2136.719831924794 | 1613.193359160794 | 49.004034610 |
| CCl4-g7491a7 | 74 | -5434.220834955758 | 4181.985286287784 | 4181.985286287784 | 20.121041820 |
| CH3Cl2-bh76clch3clts (anion) | 44 | -1665.838720696390 | 69.777683729185 | 15.093268735185 | 0 |

Eight representative active atomic tables specifically used by the N=116 minima were independently replayed: 7:7/3:1, 8:4/5:3, 14:7/5:4 (10 exact determinant checks each), capped:cert_8_8_2, capped:cert_14_14_2, capped:cert_15_15_3, shell:cert_22_22_0, capped:cert_22_22_0 (14 exact radial checks each). Total 100 exact spectral checks. This was intentionally not a duplicate of the original full 123-table, 19-case batch. The archive's proof text and original successful full replay logs remain the complete reproduction path.

Reproducibility: extract original archive, run `python replay_tables.py` then `python replay_tree.py`; to independently replay only selected records import `replay` from replay_tree and apply it to named records from certified.json, ablation.json and single_projection_certified.json. Verified exact values in the accompanying JSON. These continuum bounds improve prior certified floors but remain far weaker than chemical-scale variational energies, and the geometry gains should not be characterized as accurate physical predictions.

## Trust boundary

These are frozen research proofs with reviewed Python arithmetic, not trustless arbitrary executable submissions. For a production checker, independently bind official Hamiltonian/source hashes and use whitelist-validated data, reject shell/certificate variants and unrecognized input identities, require strict directed or exact arithmetic, and avoid disabling assertions. No original files or shared registry rows were modified in this audit.
