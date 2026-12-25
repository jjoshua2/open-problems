# Independent audit: interacting united-atom molecular continuum bounds

Scope: the 213 registered molecular certificates from proof commit `062eb319e6a77574bde680c197199c8fd28125a3` (research-index, jjoshua2/open-problems). Official QMBL data pinned to commit `8f93cdc52874c5da118c520485f6ce9b5d2eda16`.

## Findings

No invalid certificate was found. The universal transfer is a quadratic-form identity for a fixed-nucleus, open-boundary, nonrelativistic all-electron Coulomb Hamiltonian:

`H_mol - E_nn = Σ_A (Z_A/Z) U_A H_atom(Z,N) U_A†`, where `Z = Σ_A Z_A`.

Translations are unitary and preserve kinetic and electron-electron terms and the spin sector. Positive weights sum to one, so any common atomic lower bound remains a lower bound after averaging and adding nuclear repulsion. For finite basis instances, restricting the domain does not lower the continuum infimum. QMBL RULES.md §13.1 fixes N_up−N_dn, not a selected total-spin irrep; accordingly, the lower-spin-projection atomic floor also applies to higher spin projection through SU(2) symmetry. One-body orbital refilling in the actual spin sector is simpler and stronger for the currently transferred witnesses.

The underlying atomic proof was independently reviewed: (1) triangle inequality and a positive radial exponential lower bound on Coulomb repulsion; (2) optional positive Laplace-quadrature and angular tangent lower bounds; (3) completion of scalar/vector squares, leaving a nonnegative bounded radial one-body correction plus a rational scalar; (4) projection onto exact hydrogenic eigenfunctions with complementary spectrum bounded below by the next hydrogenic eigenvalue by positivity of the correction; (5) a Schur-complement lower inequality and exact negative-inertia counts bound the ordered radial levels from below; (6) hydrogenic floors bound omitted states, and Pauli filling uses multiplicity 2l+1 per spin. The exact radial integral formula, weighted angular interval midpoints, and Schur sign are consistent. No finite orbital Rayleigh quotient is used alone as a lower bound.

## Independent checks

- Fetched every one of the 217 candidate official molecule JSON files and every one of the 11 referenced atomic files at the pinned source commit. All 228 Git object hashes matched the original records and all 217 raw parameter literals matched byte-for-byte. The captured full files in `official/` let the checker independently recompute Git blob hashes; original retrieval used the trusted GitHub connector. No ECP, frozen core, or relativistic variants are included. Geometry coordinates are exactly the official decimal literals in bohr; the nuclear term includes every unordered nucleus pair.
- All 15 underlying atomic witnesses (11 referenced and 4 custom) replayed, comprising 147 exact determinant checks. The shipped atomic checker uses SymPy exact associated Laguerre polynomials and leading principal determinant signs, independently from the original numerical search and Fraction LDL code. The wrapper additionally checks every proven spectrum and fixed-spin count, exact quadrature metadata, positive weights, and rational scalar term. It refuses Python optimization because the linked atomic checker uses assert.
- A separate nuclear verifier uses rational squared distances and integer binary search rather than either the original isqrt calculation or its Decimal replay. All 1,149 pair endpoint certificates match. All 213 exact lower totals and per-electron values match the existing registry. The comparative energy values are diagnostic only; no claim of globally strongest bound or exact ground state.

## Stronger spin-specific bounds

No new orbital optimization is needed. For the three groups originally using a lower-spin-projection witness, retain the same one-body spectral floors and the same scalar constant but refill separately using the actual N_up and N_dn. This stays in the exact target spin projection and dispenses with the need to use SU(2) transfer in a checker.

- Z=N=12, spin=2: 31 molecular cases improve by 47431/100000 Ha total = 47431/1200000 Ha per electron.
- Z=N=10, spin=2: 1 molecular case improves by 51101/100000 Ha total = 51101/1000000 Ha per electron.
- Z=N=18, spin=2: one case is unchanged because the occupied orbital endpoint is degenerate; not emitted as an improvement.

The two refined exact atomic witnesses are separately rechecked with the original exact determinant verifier in the target sector. The 32 per-molecule rational results, prior bounds, source SHA, nuclear certificates, and atomic witness keys are in `spin_refinement.json`; complete reusable target-sector atomic witnesses are in `spin_refined_atomic_witnesses.json`. A synthetic listed-energy value of zero in these temporary atomic-sector replays is merely a diagnostic sentinel, not an official comparator or proof assumption.

## Reproduce

Python 3.10+ with SymPy, no network required:

    python verify_audit.py

To generate the 32-row refinement from the source witnesses:

    python verify_audit.py --write-refinement

The original archived source code and witnesses remain unchanged. The audit package contains captured full official JSON (not just params), a subset of the original radial witnesses, registry snapshot used for normalization, and the independent replay script. The offline replay matches trusted pinned Git object hashes but does not establish commit membership independently (the original connector downloaded at the pinned commit). For general verifier support, use trusted official Git objects and bind full inputs, and replace all user-controlled execution and assertions with validated data and fail-closed checks.

## Lean recommendation

Formalize the universal weighted-lower-bound composition lemma first, with finite rational arithmetic for the nuclear inverse-distance bounds. It is valuable because the core inequality is reusable and elementary. Full continuum formalization requires a functional-analytic setup for Coulomb quadratic forms, hydrogenic spectral decomposition, and variational/min-max and Schur-complement theorems; that is a significantly larger project. Do not present a Lean algebraic lemma as having certified the full physics unless all those premises are checked. An independently reviewed mathematical argument plus trusted exact arithmetic checkers is a pragmatic interim.
