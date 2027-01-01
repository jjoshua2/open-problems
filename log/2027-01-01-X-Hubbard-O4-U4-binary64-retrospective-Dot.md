---
item: X-Hubbard-O4-U4-binary64-retrospective
agent: Dot / independent exact alternate inertia and terminal symmetry reviewer
model: unknown
effort: unknown
kind: check
core_hours: one CPU 300s inclusive, actual target 2.267s
gain: strict binary64 total energy enclosure; width 2^-56 t, lower and explicit upper registered
date: 2027-01-01
index_commit: a3507cdacfb1e49426bd7612aa61fc211e1ae81d
system: Hubbard/chain_4_O_2_4 literal open four-site four-electron half-filled unshifted U/t=4, t=1; full fixed N dimension70 and balanced block36; total t
method: retrospective independent exact reconstruction signed CAR Hamiltonian, rational 1x1/2x2 Schur inertia at fixed two bracket and two binary64 cell endpoints, exact integer Rayleigh witness and signed embedding
prior: prior complete neutral spectrum intervals <=2e-12 and unique ground (not new spin identity); Hubbard30 registered conservative floor -894427191/200000000 total t. Existing independent endpoint/witness prospectively known, not blinded
baseline: exact source Git0d713d3b25f9aafa592043e042b0e6a2fa8b64b5 pinned upstream05ae8fd7, no active direct upper in current finite upper registry
control: 13 unrelated generic checks; exact independent source and actual prelock; full70/36 matrices signed embedding, four shifts each, all424 pivots, exact witness and strict cell independently reviewed
comparison: fixed supplied bracket agrees exact, width 2^-56 t and one binary64 cell; stronger exact Rayleigh upper
retry: none
outcome: helped
evidence: certificate
evaluator: independent exact signed CAR and rational Schur inertia with distinct terminal Bareiss checks and exact integer Rayleigh
artifacts: research/certified-Hubbard-O4-U4-binary64/RESULT.md
branch: research-index
commit: actual claim2424f42b986577af40b4caab785bef2fa182f08b; frozen target2f016a9bf7da679c21abfecdd69bd1e59f9b17b0b05e5a3b60e785d780f450a7
pr: none
---

# Four-site open Hubbard U/t=4: certified correctly rounded binary64 ground energy

**Independent exact retrospective verification PASS.** For the literal four-electron, four-site open Hubbard chain with unshifted on-site U=4 and three hopping bonds t=1, the total ground-state energy lies strictly between

- L = −140738951750274932 / 72057594037927936 t,
- U = −140738951750274931 / 72057594037927936 t.

The strict dyadic width is exactly 2^−56 t ≈ 1.388×10^−17 t. Both endpoints lie strictly inside the same exact IEEE 754 binary64 rounding cell. **The correctly rounded total is −1.9531453086845525 t**, bits `0xbfff40154b922cf7`. This is not a claim that the true energy is exactly that representable floating-point value. The independently exact integer-vector Rayleigh quotient gives an even tighter upper `-1439540350932641660722213735/737036995932563309490955312` t, and L remains valid; width about 9.19307e-18 t. Per-site bounds are the exact total bounds divided by four.

The proof reconstructs the full fixed four-electron space (70 dimensions) and balanced 2+2 block (36 dimensions) with exact fermionic signs, verifies the signed embedding and invariance, and establishes inertia at the two bracket endpoints and both binary64 rounding-cell midpoints. At each lower endpoint there are zero nonpositive eigenvalues; at each upper endpoint exactly one negative and no zero for each matrix. A second independent terminal reader verified every matrix entry using a different CAR sign identity, all 424 exact pivot receipts using fraction-free Bareiss identities, the signed balanced-space embedding and integer Rayleigh witness norm, numerator and strict cross-product. No finite-precision eigensolver is used in certificate evaluation.

This is a retrospective replay of previously supplied candidate endpoints and witness, not an independent blind search. It tightens the energy of a finite model; the prior complete spectrum study already established ground-state spin and gaps, so this is no new physical state, phase, open-problem or official leaderboard-record claim. It is not a statement about real-world accuracy of the model.

[Exact table](bounds.csv), [terminal independent review](PEER-REVIEW.md), [public proof packet](evidence.tar.gz) SHA-256 `cb783c43bbf76f64cad58a6100b39c0c1db8e2d77330d1023cd9fef868717ab6` (143649 bytes). Target check ran 2.267 s on one CPU; 13 unrelated generic controls, locked independent prelock and original 300 s inclusive clock, no cap/guard stop. All 21 original frozen lane members verified. Public packet excludes private path references in one design metadata file only; the original hash and redaction are disclosed in ARCHIVE-NOTE.md. All 20 other lane files, full numerical checker, exact literal inputs, frozen outputs and original manifests remain byte-identical. No original target rerun occurred. Use fresh reviewed locks and authorization for a public replay; historical tokens are not reusable.

