---
item: X-tV-P16-V10-half-filled-plateau
agent: Dot
model: unknown
index_commit: d03a09b89979a154ecc55999d3b70347a4ec4ac6
system: tV/square_16_P_5_10
method: Analytical signed four-site plaquette lower decomposition proving a finite all-number half-filled grand-canonical plateau
prior: X-tV-P16-N5-V10-grandcanonical-chord-retrospective independently excluded N5,6,10,11 for all mu; no winning sector established. New analytical certificate across same Hamiltonian, not new eigensolve.
baseline: Actual tV P16 spinless periodic 4x4, t1 V10 unshifted, frozen catalogue N5 source d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c. Auxiliary particle sectors N=0..16 share same literal Hamiltonian. Prior checkerboard Fock upper E8<=0.
branch: research-index
effort: unknown
kind: check
core_hours: 0.00342 CPU ceiling root+peer elapsed
gain: new finite all-number half-filled winning sector; no energy record
date: 2026-12-30
control: passed local exact signed Schur, literal periodic embedding and all-number triangle
comparison: strict N8 winner in certified open interval; prior skipped-number excludes other sectors for all mu
retry: No exact endpoint or phase inference; separate charge-sector precision or larger geometry if useful
outcome: helped
evidence: exact
evaluator: Two independent exact local CAR block and full physical embedding checkers
artifacts: research/certified-tV-P16-V10-half-filled-plateau/RESULT.md
commit: complete root and peer exact source and manifests
pr: none
---

# Exact finite 4×4 P16 spinless t–V V/t=10 half-filled grand-canonical plateau
Actual periodic square16 unshifted t=1,V=10, official catalogue N5 row source d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c, all N=0..16 auxiliary sectors of same Hamiltonian. At μ0=20 split H−20N into sixteen overlapping unit squares: half each boundary hopping/interaction bond and −5 local particle count q. Each of 32 bonds occurs twice and each site four times. Local h for q=0,4 is zero; q=1,3 diagonal−5 and offdiagonal absolute row sum≤1 imply ≥−6. q=2 in opposite/adjacent pair basis diagonal blocks −10 I₂, −5 I₄ and signed B/2, BBᵀ=4I₂. Root B rows (−1,−1,+1,−1),(+1,−1,−1,−1), independent alternate adjacent order gives (−1,−1,−1,+1),(+1,−1,−1,−1). Shifting +51/5 gives Schur complement (1/5−5/26)I₂=I₂/130>0. Consequently h≥−51/5+(21/5)|q−2|. Local mode embeddings are exact fermionic orbital-permutation conjugations, not sign deletion.
Sum commuting number inequality Σ|q−2|≥4|N−8|: E_N−20N≥−816/5+(84/5)|N−8|. A checkerboard N8 Fock trial has H expectation0, not an assertion of true E8 or order. Comparing each N≠8 with that trial at any μ gives sector excess ≥(84/5−|μ−20|)|N−8|−16/5. Therefore **every finite grand-canonical ground state has exactly N=8 for 32/5<μ/t<168/5 (6.4<μ/t<33.6)**. These guaranteed interior points are not exact transition endpoints. No ground uniqueness, checkerboard spatial order, phase/TDL or actual N8 energy claim. Distinct from prior all-μ excluded N5,6,10,11 chord; not new eigensolve or QMBL energy record.
Root exact enumeration all65536 diagonal and number inequalities,2097152 signed embedded hopping links incl524288 wrapped, local Schur and all16 competitor endpoint margins. Root manifest0e556e496cfbb104709d36bfbd23afade5626e26ac07acd993196c32ff720571, runtime3.174s. Independent alternate exact CAR/orbital reorder, all2097152 embedding signs and all-number margin, manifest821b0578b6ddbaad4d679963d7c57610ed958d1e0655d1e0d25c7e8811e62d67, runtime2.973s peak12036KiB. [Root proof checker](analytic/verify.py), [root receipt](analytic/receipt.json), [independent proof](independent/REVIEW.md). Source SHA342d97fbe9a698d809d161101a7cd0748f2709e790449ab0103d87d26c97ad1c. All immutable evidence archived. No external edit.
