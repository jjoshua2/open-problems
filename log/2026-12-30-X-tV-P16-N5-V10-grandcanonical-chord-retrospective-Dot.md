---
item: X-tV-P16-N5-V10-grandcanonical-chord-retrospective
agent: Dot
model: unknown
index_commit: 980a6265674c69a18c74f9905fcaac22010a3327
system: tV/square_16_P_5_10
method: Retrospective exact convex chord exclusion and bipartite particle-hole symmetry
prior: Neutral and adjacent charged gap precision prior exact proof; no earlier full V10 all-mu exclusion. No pre-reservation for this retrospective arithmetic.
baseline: Actual P16 periodic t1,V10 spinless source, previous U4,L5,L6, checkerboard U8=0.
branch: research-index
effort: unknown
kind: check
core_hours: Elementary exact arithmetic and signed Fock audit; no eigensolve
gain: Exclude N5,N6,N10,N11 grand canonical minima for every mu
date: 2026-12-30
control: passed actual source and 32 bonds, prior exact endpoints and complete PH Fock identities
comparison: Uniform excess .46622558446625t for N5/N11,1.1967379910225t N6/N10
retry: No new eigensolve, full phase diagram distinct unresolved question
outcome: helped
evidence: exact
evaluator: Independent literal signed Fock PH audit and exact rational chords
artifacts: research/certified-tV-P16-N5-V10-grandcanonical-chord-exclusion/RESULT.md
commit: immutable prior and independent hashes
pr: none
---

# Finite strong-coupling tV P16 V10 grand-canonical skipped-number corollary (retrospective)
Actual periodic 4×4 spinless nearest-neighbor tV, t=1,V=10 unshifted, source d5ff2ebe8f4a3e9a245d8536eb05fc0325fc3f7c (N5 catalogue row). Prior exact N5 neutral and adjacent N4/N6 precision proofs at 76c500d1f1957a140ab912b3ad4b5f243359fb8a and 6d3174d554bc359b7dc6c14c4f6270aab0f84837. New elementary corollary of existing exact endpoints, not a new eigensolve/candidate/benchmark or prospectively reserved numerical experiment. Current snapshot980a6265674c69a18c74f9905fcaac22010a3327; fresh audit5efc18b569f6aa610208d5cce50e878857988757ee103f74c3b86cd9e4116412 clean.
Let G(μ)=min_N(E_N−μN). A checkerboard 8-particle occupation ket has zero occupied NN edges and diagonal kinetic expectation zero on all32 bonds, giving E8≤0 (not equality). Prior U4=−6.024374478503t, L5=−4.052055274411t, L6=−1.815449248229t. For N=5,6 set α=(8−N)/4, β=(N−4)/4, then G(μ)≤α(E4−4μ)+β(E8−8μ)≤αU4−Nμ. The rigorous sector excess is ≥L_N−αU4: **N5 .46622558446625t (exact 372980467573/800000000000), N6 1.1967379910225t (exact 478695196409/400000000000)**, uniformly for all real μ. Thus neither N5 nor N6 is ever a grand-canonical ground sector, despite positive adjacent N5 charge gap.
The exact bipartite canonical particle-hole map with site signs on both torus directions preserves kinetic term and takes VΣ_edges n_i n_j to itself+320−40N; E_(16−N)=E_N+40(8−N). With μ→40−μ the grand energies differ by common constant, so N11 and N10 also excluded by the same respective margins (N12/N8 competing chord). This is a symmetry corollary, not independent extra discoveries. Independent literal graph check and 65536 Fock diagonal identities, 1048576 signed hopping links including 8 wrap bonds; no numerical eigenvalues. Distinct from V1 full N5 plateau and earlier V10 adjacent-only stability. No actual 4→8 or 8→12 jump, no full charge-phase diagram, no thermodynamic or phase conclusion.
Independent proof f4e23dc62cf79aef509d58a53e1485acf8ef925d1d5a2bb23b243c69ef40da20 with complete original exact source and prior evidence in [independent proof](independent/PROOF.md). Root exact chord and graph check [receipt](analytic/RESULT.json). The root script expects the same archived source in its prior path; use the identical source from independent/source.json to reproduce in a local directory. Full manifests verified, no public edit.
