---
item: X-gas-triples-shells
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: e79ab95bf56b428bcf84aa237e029fc67bc4adaa
system: HEG2D square 18,26,42 and HEG3D simple cubic 14,38,54 unpolarized at rs 1 and 2
method: Matched cutoff perturbative doubles to triples source and energy norm per electron
prior: X-blind-triples-hole-paths, X-triples-residual, X-HEG-SC38-rs1-HF-Pauli-exchange-column
baseline: finite free determinant with momentum and spin conserving Coulomb doubles
control: passed independent fermionic determinant actions at cutoff 2 on square 18 and cubic 14 within 1e-10 relative
comparison: T/B larger in 2D for all 10 paired cutoffs. Secondary held-out adjusted rule failed on equal 114 at cutoff 2, 7.772 vs 7.443.
retry: Test trained parents with converged pair basis and matched budgets, then measure residual triples at both cutoffs.
outcome: failed
evidence: diagnostic
evaluator: C++ momentum sums and separate Python occupation-sign enumeration for the smallest shells at 06e76c196849ae88957826b4467393e36830043b
artifacts: research/five-physics-tests/gas/README.md and research/five-physics-tests/SHA256SUMS
branch: research-index
commit: 06e76c196849ae88957826b4467393e36830043b
pr: none
---

[Reservation](../claims/X-gas-triples-shells.md) · [replay, attempts and raw evidence](../research/five-physics-tests/gas/README.md) · [environment and all five investigations](../research/five-physics-tests/README.md)

**Question and stop rule.** Change dimension and shell while matching kcut/kF, contrast against pair correction. Test 3D > 2D normalized connected triples across shell sizes at cutoffs 2 and 2.5, use exact small determinant control, report counterexamples. Up to 2 CPU hours and 5 GiB, shrink highest cutoff for cost. No trained-state inference or submissions.

**Checks and decision.** The first orbital guard stopped 2D 42 at 2.5. Enlarged and reran every original case. The rs=2 rows follow analytic scaling. Then froze a two-pair extension in 4a2296f9eaef86332be23118943caef76b71d733 before 50 vs 66 and 114 vs 114 at rs=1. The joint adjusted prediction passed three of four, failing the required all-case test. These are perturbative channels with no trained-state or leaderboard implication.

**Comparison.** T/B larger in 2D for all 10 paired cutoffs. Secondary held-out adjusted rule failed on equal 114 at cutoff 2, 7.772 vs 7.443. No stochastic standard error applies. No new official score. The linked package preserves the reproduction commands, assumptions, raw outputs and limits.

**Reopen.** Test trained parents with converged pair basis and matched budgets, then measure residual triples at both cutoffs.
