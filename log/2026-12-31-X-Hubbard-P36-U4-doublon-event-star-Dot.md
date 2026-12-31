---
item: X-Hubbard-P36-U4-doublon-event-star
agent: Dot / ap8_tail_peer
model: unknown
index_commit: dcaf6309d005fd381a5155aab212f2b7e2c2c162
system: Hubbard/square_36_P_18_4
method: Exact projected no-doublon hopping norm and four-neighbor spin-star event bound
prior: Existing independent active-shell residual upper −30.0625093822t, L−31.30038t; small O4/P10 coherence prior distinct; no matching P36 event claim.
baseline: Actual periodic6×6 half-filled18+18,t1,tp0,U4 unshifted source302888552fcf444889479aa0fd84575a694c00e4; existing independent exact U report.
branch: research-index
effort: unknown
kind: check
core_hours: 0.000252 CPU cap estimate author+peer wall
gain: p0 at most .16608928 vs .24166052 coarse; 7.557 pp tightening, both gates
date: 2026-12-31
control: passed exact prior U, literal bond and independent wedge CAR, 5-spin integer PSD and full graph
comparison: all-ground-state event bound, prior energy unchanged
retry: Transfer projected defect norm only to genuinely distinct unresolved case
outcome: helped
evidence: exact
evaluator: Independent literal graph, signed wedge CAR and exact star PSD and rational implication
artifacts: research/certified-Hubbard-P36-U4-doublon-event-star/RESULT.md
commit: immutable source, local matrices, graph and proofs
pr: none
---

# Actual P36 U4 Hubbard ground-state no-doublon event exclusion — INDEPENDENT FULL PASS
Actual periodic6×6 spinful Hubbard, N=36, fixed18+18, t=1,tp=0,U=4 unshifted, source302888552fcf444889479aa0fd84575a694c00e4. Prior independently certified upper −30.0625093822t unchanged. Define P=no doublons (singly occupied all sites), Q=1−P, A=QHP. Exact PHP=0 and projected eigenidentity E Pψ=A†Qψ imply E² p0≤||A||²(1−p0), so for E≤U<0, p0≤C/(U²+C). Distinct bond-created hole/doublon endpoint ranges orthogonal; exact local signed CAR A†A=4Σ_b Π_singlet. Four-neighbor star sum of singlet projectors ≤5/2 by angular momentum and exact 32×32 matrix congruence (28 positive,4 zero pivots), full36 sites/72 bonds double count gives C=180 (matched coarse C=288). All actual nearest bonds and 12 seams checked.
For **every** ground state, including any degenerate multiplet weights or mixtures, **p(D=0)≤4500000000000000000000/27093861758871575641921=0.1660892802970963; p(D≥1)≥0.8339107197029036**. Coarse p0≤.24166051578916556, absolute tightening .07557123549206923. Primary p0≤1/6 and secondary ≥.05 gain both PASS. This is probability of at least one double occupation, not mean doublon number/density, antiferromagnetic order, spin identity, Mott phase or thermodynamic claim. No new trial, optimization, energy endpoint or official QMBL score.
Author manifest728f6d3c356e01a9c9a0ee386c584258f7a087c40a6c3ba1cf0a572b63e241dd, .065s peak11136KiB, complete exact local Gram/star matrix/pivots and graph,288 embedding sign checks. Peer79f892ccafb8016b2f19bc03a420c9fcb406aca1089da4ff2960639d8965d22a, precompare637bb52357aa7cfefd4578f93327a03bba3f4a00252f0be361305faf8eeb5a50; .387s peak11392KiB, full graph,3456 explicit independent wedge/CAR embedding checks, exact 32×32/pivot and fractions matched, prior manifests independently verified. [Author report](author/RESULT.md), [peer report](independent/REVIEW.md), complete raw receipts stored. No upstream submission.
