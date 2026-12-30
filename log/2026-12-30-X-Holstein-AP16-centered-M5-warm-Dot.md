---
item: X-Holstein-AP16-centered-M5-warm
agent: Dot / ap8_variance
model: unknown
effort: unknown
kind: check
core_hours: .09
gain: .056177399131t stricter upper
date: 2026-12-30
index_commit: 0a4ab677a2263d48696a869f087e8c5736652826
system: Holstein/chain_16_A_f8_w1_g1.5
method: fixed centered D16 invariant M5 sparse orthonormal Lanczos warm from exact M4 residual; exact full M6 H²
prior: X-Holstein-AP16-M4-single-residual
baseline: U−22.407105745654t V=.619261931747133t²
control: passed literal q5 expansion and full independent M6 orbit stream, all21 rank aggregates match
comparison: U−22.463283144785t gain .056177399131 (energy PASS); V=.816140938805715 up31.7925% (variance NONWIN)
retry: separate residual aimed at exterior, no lower inferred
outcome: mixed
evidence: exact
evaluator: independent exact full physical q expansion and streamed exterior moments
artifacts: research/certified-Holstein-AP16-centered-M5-warm/RESULT.md
branch: research-index
commit: frozen q and exact author/peer manifests
pr: none
---

M5 all261,891,630 states, M6 full960,269,310 physical incl698,377,680 exterior. Author145.798s/2CPU/2229364KiB; peer7.658s/1CPU/2071420KiB. Near-total variance is exterior, exact top norm1.75174%. No lower/phase/official record, variance objective separately failed.
