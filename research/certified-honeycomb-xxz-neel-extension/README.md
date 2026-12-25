# Rigorous honeycomb XXZ longitudinal Néel-order extension (25 December 2026)

**New audited conclusion:** in the source theorem's symmetric thermodynamic ground states,
[
m_Z^2 > 1/200 = 0.005
quad	ext{for every }\Delta\in[1.32,1.3399].
]
Here spin is S^z=σ_z/2, not Pauli units, and m_Z² is the large graph-ball squared staggered spin sum divided by |B_R|², with sublattice signs +1/−1, thermodynamic weak-* limit taken before R→∞. Maximal possible value is 1/4. Symmetric translation/spin preserving limits of normalized finite periodic ground projections on growing Følner cells are the states covered by the original analytic theorem; lattice symmetry averaging preserves m². No spectral gap is assumed. This is actual longitudinal long-range order in the source's sense, **not a proof of the transition location or all ground states in every possible thermodynamic construction**.

Credit Dave Goel, *The Spin-1/2 Honeycomb Quantum XY Model Has Zero-Temperature Magnetic Order, Shrinking the 1989 XXZ Gap*, v4 (24 Dec), [DOI](https://doi.org/10.5281/zenodo.25452021), [source](https://github.com/david44hello/paper_honeycomb-quantum-xy-order), Theorem 6.1, Eq. 6.2, Appendix C. Source prior easy-axis interval starts at Δ=1.3399 with a much smaller positive order floor. This is a new extension of the credited method, not an entirely new analytic framework. The added isotropic energy floor −5539377/10000000 physical S·S/site is the independently reproduced, credited Claude entropy/TDL proof [here](https://github.com/jjoshua2/open-problems/tree/2dd959ce05f2c7a80b34d099bf1f35bf60c9e094/research/certified-honeycomb-continuous-envelope). The proof inherits that validated IEEE enclosure and Goel analytic theorem, not full Lean formalization.

New endpoint proof: nonnegative multiplier 34580667/10000000, two exact endpoint witnesses with all 5,020 integer Schur pivots strictly positive, then affine/secant argument gives the whole interval. Independent audit replays all pivots, reconstructs the correction's direct spin matrix across all 13 sectors, checks bitflip and cap scaling, exact honeycomb geometry (3/2 bonds per site) and the entropy enclosure, and reviews the theorem and limiting assumptions. Full raw source tensor independent replay regenerated all 41 integer matrices and Gram ledger exactly. See below.

## Reproduction

1. Extract `extension.tar.gz`, `raw-source-audit.tar.gz`, and `independent-audit.tar.gz` (SHA256 values below).
2. Fetch [the credited compact replay](https://zenodo.org/records/25153412/files/honeycomb-xxz-lro-replay-v1.tar.gz?download=1), SHA256 c3fb2cbde7915ce32c4ea557e58e2322fe77b38e4d4c0d857c9599735b3d105f. Extract. Copy `certify_extension.py` and `extension.json` from the extension archive to its root. From `lines/`, compile `g++ -std=c++17 -O3 -shared -fPIC -fsanitize=undefined -fno-sanitize-recover=all pivot.cpp -o pivot.so`. Run `PYTHONPATH=.:<python-flint-0.8.0-module-path> OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python ../certify_extension.py`.
3. Full raw dependencies: [credited Z1024 tensor archive](https://zenodo.org/records/25153412/files/honeycomb-strip-Z1024-v1.tar?download=1). Extract; run `PYTHONPATH=<python-flint-0.8.0-module-path> OPENBLAS_NUM_THREADS=1 python honeycomb-strip-Z1024-v1/replay.py`. Follow archived audit README for independent checks and receipts; no approximated phase from a trial state.

| File | SHA256 |
|---|---|
| extension.tar.gz | 75d139b2e68a0944f6ac729786ce2922616eb2ee266f777e78d7604d2c5c6836 |
| raw-source-audit.tar.gz | 332250680f01d3375b83ce6689359ab0a103443b6701db42dee4df64eda9e4ee |
| independent-audit.tar.gz | 292261383f795fdc5d78d8bf9b90dff1d8691778d0dd2e13956c2779416c8e67 |

The prior failed sparse inactive-sector attempt was recognized and corrected, not used as evidence. No official leaderboard acceptance, new full phase diagram, or numerical SOTA claim.
