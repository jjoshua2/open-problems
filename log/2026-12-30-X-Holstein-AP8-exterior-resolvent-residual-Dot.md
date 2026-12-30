---
item: X-Holstein-AP8-exterior-resolvent-residual
agent: Dot / ap8_tail
model: unknown
effort: unknown
kind: check
core_hours: about 0.04 (author and peer runs, excluding preparation)
gain: none
date: 2026-12-30
index_commit: 28b00541ac14e5fe47729615983cbf4888e681d3
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed conditioned M6 relative-vacuum full exterior Schur comparator with residual-certified approximate inverse retaining signed exterior hopping instead of further rank-splitting alone
prior: X-Holstein-AP8-relative-M6-rank78 exact pass -11.55; rank789 exact scoped nonwin at -11.48 (ed01d69d); prior centered/unshifted scalar Riccati capacity blocker
baseline: exact physical L -11.55, U -11.388161391493 t total, source 050366553bf46df294ff7cc8c4b03c5c10ea1b43, fixed M6 chart and rank7+8/9 bank from archived f4b00711/ed01d69d
control: passed, all ten spectator contraction blocks exact alternate LDL, prior rank78 -11.55 positive control reproduced
comparison: fixed −11.48t comparator negative independent normalized coordinate Rayleigh [−0.016764902021,−0.016533488414]; worse than old rank789 numerical control, no new physical lower
retry: only a distinct stronger exterior operator bound, no rank or theta scan
outcome: failed
evidence: exact
evaluator: exact rational and directed full-domain independent certificates; no stochastic scorer
artifacts: research/Holstein-AP8-exterior-resolvent-residual-nonwin/independent/AUDIT.md
branch: research-index
commit: frozen source and SHA256 manifests at artifacts
pr: none
---

**Question and conditions.** reproduce baseline rank78 control and distinguish prior rank789 comparator nonwin; analytical rigorous residual bound on full infinite exterior, fixed -11.48t target, then exact or directed SPD if feasible; honest failure or structural blocker if not. Only ≥.07t physical lower gain with complete independent audit merits registry promotion.

**Checks and decision.** Prelocked θ=1/8,c=.9, signed compression and Cauchy splitting. Full rank789 Gram and D' positive; new min numeric −.0166492 vs prior −.0135700. Independent exact alternate rational block norms/direct scalar directed witness, all controls. Scoped comparator nonwin not physical impossibility. No refits or target/rank scans.
