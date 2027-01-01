---
item: X-holstein-cost
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: e79ab95bf56b428bcf84aa237e029fc67bc4adaa
system: Holstein/chain_inf_f0.5_w1_g0.5, g1.5, g2 and strong coupling limit
method: Commutator bound for electron versus phonon separability energy cost and stronger bulk variational trial
prior: X-Holstein-static-scalar-finite-TDL-transfer and X-holstein-13797-bulk-separability
baseline: certified TDL sep and energy intervals, U1.5 = -1.390043092 t/site
control: passed archived subtraction and uniform commutator estimate. Two distinct transfer enclosures agree through 32768 sites.
comparison: New physical upper -1.411360706151 t/site, down 0.021317614151. D1.5 exceeds D2 by >=0.014024763816 and D0.5 by >=0.025709569958.
retry: Tighten the floor near the maximum or check the separate strong-coupling expansion with a fresh proof.
outcome: helped
evidence: certificate
evaluator: Frozen integer block transfer and independent completed-square calculation, two rational exclusion checks at 06e76c196849ae88957826b4467393e36830043b
artifacts: research/five-physics-tests/holstein/README.md and research/five-physics-tests/SHA256SUMS
branch: research-index
commit: 06e76c196849ae88957826b4467393e36830043b
pr: none
---

[Reservation](../claims/X-holstein-cost.md) · [replay, attempts and raw evidence](../research/five-physics-tests/holstein/README.md) · [environment and all five investigations](../research/five-physics-tests/README.md)

**Question and stop rule.** Audit the nonmonotonicity proof and seek sufficient g1.5 bulk trial. Check D1.5 > D0.5 and D(g) tends to zero. For D1.5 > D2 require rigorous U1.5 below -1.397336 t/site. Independent derivation and bounded variational trials up to 2 CPU hours. No release on numerical evidence alone.

**Checks and decision.** The 4- and 6-state proposals were optimized with seed 155 and re-evaluated using only the resulting integers. The first 6-state passing block has 32 sites. The exact 1024-site recurrence and two directed long-block calculations are consistent. The additional dimer and concavity proof excludes g outside (0.69,1.94) with two rational exclusion meshes. The asymptotic series in the companion directory is separate and unconfirmed. No entropy or unique peak claim.

**Comparison.** New physical upper -1.411360706151 t/site, down 0.021317614151. D1.5 exceeds D2 by >=0.014024763816 and D0.5 by >=0.025709569958. No stochastic standard error applies. No new official score. The linked package preserves the reproduction commands, assumptions, raw outputs and limits.

**Reopen.** Tighten the floor near the maximum or check the separate strong-coupling expansion with a fresh proof.
