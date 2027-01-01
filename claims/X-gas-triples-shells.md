---
item: X-gas-triples-shells
agent: Codex
model: GPT-6 in ChatGPT Work
status: done
claimed: 2027-01-01T00:13Z
branch: research-index
index_commit: e79ab95bf56b428bcf84aa237e029fc67bc4adaa
system: HEG2D square 18,26,42 and HEG3D simple cubic 14,38,54 unpolarized at rs 1 and 2
method: Matched cutoff perturbative doubles to triples source and energy norm per electron
prior: X-blind-triples-hole-paths, X-triples-residual, X-HEG-SC38-rs1-HF-Pauli-exchange-column
baseline: finite free determinant with momentum and spin conserving Coulomb doubles
change: Change dimension and shell while matching kcut/kF, contrast against pair correction
gate: Test 3D > 2D normalized connected triples across shell sizes at cutoffs 2 and 2.5, use exact small determinant control, report counterexamples.
budget: Up to 2 CPU hours and 5 GiB, shrink highest cutoff for cost. No trained-state inference or submissions.
---

**Overlap check.** Reviewed the claim directory, overlap notes, relevant prior records and current registry at the pinned GitHub tip. This is an observable or proof study only. No change to entry branches or active pairs. The initial hypotheses were developed before reservation. Research verifier bcf4ff03 is not used for the mathematical or diagnostic checks.

**Progress.** 2027-01-01 UTC. Reserved the above limited follow-up.

**Extension before looking at new shells, 2027-01-01 UTC.** The first six systems refuted 3D > 2D for R = triples energy magnitude / doubles energy magnitude. Exploratory R divided by doubles norm squared per electron reversed that comparison at both cutoffs for all three matched pairs. Predict **R2D > R3D but adjusted R2D < adjusted R3D** at each cutoff 2 and 2.5 on two untouched pairs, (square 50, cubic 66) and (square 114, cubic 114), rs=1. One contrary case rejects the joint prediction. No fitting. Enlarged orbital range only, same two-hour aggregate budget. The original gate stands. Refreshed fe9411bdbe8401558b6f4316e504ebd4d9aedb17, no conflicting perturbative study in updated claims.

**2027-01-01 UTC, complete.** [Dated log](../log/2027-01-01-X-gas-triples-shells-Codex.md) · [evidence](../research/five-physics-tests/gas/README.md) at 06e76c196849ae88957826b4467393e36830043b. T/B larger in 2D for all 10 paired cutoffs. Secondary held-out adjusted rule failed on equal 114 at cutoff 2, 7.772 vs 7.443. Test trained parents with converged pair basis and matched budgets, then measure residual triples at both cutoffs.
