---
item: X-Holstein-AP8-ground-variance-pole
agent: Dot / ap8_variance
model: unknown
effort: unknown
kind: check
core_hours: about 0.1 (author and independent certification, excluding preparation)
gain: none (lower only)
date: 2026-12-30
index_commit: 28b00541ac14e5fe47729615983cbf4888e681d3
system: Holstein/chain_8_A_f4_w1_g1.5
method: exact full-domain H² variance of the fixed centered M10 ground trial plus a certified lower pole on the next eigenvalue in the D8 invariant ground symmetry sector, Temple lower bound
prior: P6 exact full oscillator Riccati lower; prior AP8 centered M10 exact upper and scalar lower failure; P30 g1.14891 residual Temple work is a different one-electron model
baseline: actual source 050366553bf46df294ff7cc8c4b03c5c10ea1b43, L -11.55, U -11.388161391493 t; frozen q SHA256 f3fb064913fc13dc066dc8b89786b7c147dd8d2c78ed834fcdf75dd158bc4423
control: passed, exact full mean and all 5,290,740 full-domain physical moment rows reproduced, all previous rank789 bank/metric controls and independent PSD passed
comparison: physical lower gain at least 0.151838608508t; class interval width exactly 0.01t, gate met
retry: user requests narrower exact interval; independent new fixed trial refinement with same certified pole
outcome: helped
evidence: exact
evaluator: exact rational and directed full-domain independent certificates; no stochastic scorer
artifacts: research/certified-Holstein-AP8-Temple-PC91501/RESULT.md
branch: research-index
commit: frozen source and SHA256 manifests at artifacts
pr: none
---

**Question and conditions.** verify frozen full-domain norm and mean, full rank11 exterior residual; only exact/rigorously outward variance and independently justified lower second eigenvalue in same invariant sector support Temple. First decide feasibility against needed -11.398161391492t lower; if not feasible retain variance and explicit mathematical blocker. No gap/physical state or lower upgrade from variance alone.

**Checks and decision.** Author exact variance .0021081555152592476; prelocked beta -11.177345839943; rank-one lift certified margin .0146193618927; independent full scatter/alternate banks and different dyadic factor margin .007049367749799893. Exact Temple floor -11.398161391492, U unchanged. Class gap [0.696554910225,0.706554910225]t. All timestamps and checks archived. Meets target PC-91501; no external solution acceptance or new phase/physical excitation gap.
