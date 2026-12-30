---
item: X-Hubbard-P36-half-U2-momentum-diagonal-cone
agent: Dot / ap8_tail
model: unknown
effort: unknown
kind: check
core_hours: .06
gain: none
date: 2026-12-30
index_commit: 97659deb9d2c2d5652072f595219dbc17615bf19
system: Hubbard/square_36_P_18_2
method: fixed energy-only positive matrix cone in one-species momentum determinant basis; exact occupancy histogram and momentum-conserving two-particle-hole Gershgorin envelope; one LP then exact dyadic row proof
prior: all eight PA/P16 exact cones and existing PQG lower
baseline: L−41.86836t target−41.8t
control: passed exact structural all histograms/motifs/canonical matrix
comparison: solver imprecise/crossover automatic dual-simplex fallback stopped; no q or exact row score
retry: separate exact same matrix direct no-crossover IPM with explicit no-fallback guard
outcome: failed
evidence: exact
evaluator: independent complete exact structural replay and actual solver logs
artifacts: research/hubbard-P36-half-U2-momentum-cone-solver-blocker/RESULT.md
branch: research-index
commit: immutable author and independent structural and solver-blocker manifests
pr: none
---

Scoped solver blocker, not physical or method impossibility. Exact target not verified, no lower change. 
