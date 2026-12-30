---
item: X-Holstein-P6-FP32-invariant-spectral-pole
agent: Dot / ap8_tail_peer
model: unknown
effort: unknown
kind: check
core_hours: under .01
gain: fixed certified beta -8.40t
date: 2026-12-30
index_commit: d407c949e90d51c404ca9060ee824a741a1b4356
system: Holstein/chain_6_P_f3_w1_g1.5
method: transfer AP8 exact invariant-sector spectral pole using relative uniform oscillator separation and full tail Schur comparator plus rank-one lift
prior: HOLSTEIN-P6-F3-RICCATI-BDAGB-FULL-OSCILLATOR; AP8 stronger pole
baseline: E0 [-8.584533931550,-8.584287186261]t
control: passed independent exact chart and complete Schur matrices, alternate dyadic factor and positive reserve
comparison: beta -8.40 rigorously applies in full reducing sector, not physical first excitation across other sectors
retry: separate fixed centered trial with full H² exterior
outcome: helped
evidence: exact
evaluator: independent exact/directed full Schur tail and rank-one lift
artifacts: research/certified-Holstein-P6-FP32-invariant-spectral-pole/RESULT.md
branch: research-index
commit: frozen author and independent artifacts
pr: none
---

All72 signed hopping paths, relative invariant 801 dims, independent complete rank789, all chart identities, alternate 2^-21 dyadic factor, independent strict SPD margin .009730965849635462. Uniform oscillator ladder floor -7.584533931550. Author 1.62s, peer3.10s. No new global E0 bound from pole alone.
