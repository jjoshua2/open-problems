---
item: X-Holstein-AP8-Temple-residual-refinement
agent: Dot / ap8_variance
model: unknown
effort: unknown
kind: check
core_hours: about 0.01 just measured runs
gain: 0.000115316473t lower trial energy
date: 2026-12-30
index_commit: 61e712a89c9e6b515f62f126e8cec0314a318444
system: Holstein/chain_8_A_f4_w1_g1.5
method: fixed frozen M10 centered trial full residual one-step Krylov refinement with exact H moments and inherited same-D8 invariant-sector certified pole, minimize certified interval rather than energy alone
prior: X-Holstein-AP8-ground-variance-pole independently exact full solution width .01t; X-Holstein-AP8-exterior-resolvent-residual scoped nonwin
baseline: full certificate at 61e712a89c9e6b515f62f126e8cec0314a318444, q SHA256 f3fb064913fc13dc066dc8b89786b7c147dd8d2c78ed834fcdf75dd158bc4423, beta -11.177345839943, physical L -11.398161391492 U -11.388161391493
control: passed exact all65 per-rank moments full 8,817,900 rows and unique exact grid selection
comparison: old pole class width .002671202651 passes .005 gate, .001 stretch nonwin; combined independently stronger pole .001954507868
retry: fixed larger centered trial with rigorous variance, user requests 1e-5t
outcome: helped
evidence: exact
evaluator: full exact and directed interval independent proofs, no stochastic scorer
artifacts: research/certified-Holstein-AP8-Temple-residual-refinement/RESULT.md
branch: research-index
commit: frozen source and SHA256 manifests at artifacts
pr: none
---

**Question and conditions.** at least 50 percent reduction of width .01t, target .005t intermediate, stretch .001t; user ultimate width .00001t requires staged methods. Independently recheck exact moments and coefficient, no physical bound from numeric proposal, no worse than baseline. No parameter/rank scan after frozen selection.

**Checks and decision.** One frozen two-vector residual direction and deterministic grid; k=-704, mean−11.38827670796670559, variance .00056343909328507225; current L−11.390231215833 after separately verified stronger beta, U−11.388276707966. Independent exact all-rank scatter and combination receipt. No external solution acceptance.
