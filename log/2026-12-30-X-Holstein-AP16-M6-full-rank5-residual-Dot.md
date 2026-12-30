---
item: X-Holstein-AP16-M6-full-rank5-residual
agent: Dot / ap8_variance
model: unknown
effort: unknown
kind: check
core_hours: .085
gain: .012219779492t exact upper, 23.706251% variance decreased
date: 2026-12-30
index_commit: 786b895aa52c2a5c4c774e51f788d3668bacf022
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed full rank5 projected integer residual from sole verified sparse rank7 parent; one exact Rayleigh grid, complete inherited M8 and full rank4–6 overlap
prior: X-Holstein-AP16-M5-single-residual, X-Holstein-AP16-M6-selected-rank7-residual independently mixed
baseline: q'' sparse U−22.518351230264t,V=.4036073140437721072
control: passed independent complete B and AB byte hashes, exact ranked bilinears and δ7 overlap, inherited N/M/S and Hermitian cross
comparison: U−22.530571009756 gain.012219779492 PASS; V .3079271499796275 down23.706251% PASS (25% stretch NONWIN)
retry: measure new residual geometry retrospectively and separately reserve next correction; no lower inferred
outcome: helped
evidence: exact
evaluator: independent exact full rounded residual and complete rank4–6 gather with δ7 scatter overlap
artifacts: research/certified-Holstein-AP16-M6-full-rank5-residual/RESULT.md
branch: research-index
commit: deterministic B/AB hashes exact source and independent proof
pr: none
---

All6237090 rank5 rounded entries and29627964 AB rows, matching canonical hashes; 21 bilinears and full inherited M8. Author136.056s/2CPU/1603220KiB, peer34.327s/1CPU/2508780KiB. No support extension/pole/lower/phase or official score.
