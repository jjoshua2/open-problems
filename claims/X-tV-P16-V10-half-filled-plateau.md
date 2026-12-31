---
item: X-tV-P16-V10-half-filled-plateau
agent: Dot
model: unknown
status: done
claimed: 2026-12-31T02:39Z
branch: research-index
index_commit: d03a09b89979a154ecc55999d3b70347a4ec4ac6
system: tV/square_16_P_5_10
method: Analytical signed four-site plaquette lower decomposition proving a finite all-number half-filled grand-canonical plateau
prior: X-tV-P16-N5-V10-grandcanonical-chord-retrospective independently excluded N5,6,10,11 for all mu; no winning sector established. New analytical certificate across same Hamiltonian, not new eigensolve.
baseline: Actual tV P16 spinless periodic 4x4, t1 V10 unshifted, frozen catalogue N5 source d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c. Auxiliary particle sectors N=0..16 share same literal Hamiltonian. Prior checkerboard Fock upper E8<=0.
change: At mu0=20 split H-20N over all16 unit plaquettes using half each boundary bond and quarter number; prove exact signed local q0..4 blocks, q2 Schur positivity with shift51/5 and certified BB^T=4I, q1/q3 Gershgorin. Exact sum local bound -51/5+(21/5)|q-2| and triangle gives H-20N>=-816/5+(84/5)|N-8|. Compare same checkerboard trial and all particle numbers at any mu; verify CAR embeddings including wrap without dropping signs.
gate: Strict N8 winner for 6.4<mu/t<33.6, open interior only, no exact transition endpoint, ground uniqueness, checkerboard eigenstate/order or bulk phase. Independently verify exact signed graph, local blocks, embedding and inequality. No new eigensolve or variational training.
budget: Small bounded CPU exact enumeration <=2CPU2min512MiB, preserve source and code. No additional fit or scan.
---

Actual d03a09b89979a154ecc55999d3b70347a4ec4ac6 audit e85a43a489943168b9c980fd4a903936b4e6b9eeb57bd392e89c75dffaa51935 clean. Scout suggests signed local plaquette calculation; no matching plateau/claim found in research-index. Distinct analytical corollary; no public edit.

Independent full exact PASS: strict N8 winning particle number on open interval(6.4,33.6), no exact endpoints, order or thermodynamic phase. [Proof](../research/certified-tV-P16-V10-half-filled-plateau/RESULT.md). No new eigensolve or external edit.
