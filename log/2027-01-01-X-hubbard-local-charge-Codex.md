---
item: X-hubbard-local-charge
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: e79ab95bf56b428bcf84aa237e029fc67bc4adaa
system: Hubbard half-filled open and periodic 4,6,8,10,12,14 sites U/t 0,2,4,8,12
method: Kinetic decomposition by change in total double occupancy versus global empty doublon sector
prior: certified-Hubbard-P10-U4-kinetic-doublon-coherence and O4 U4
baseline: O4 and P10 coherence fractions 0.80234284 and 0.33784559
control: passed O4 .8023428378 and P10 .3378455864 global controls. Parity and double commutator agree on all 57 cases.
comparison: At U4 P6 to P14 global -0.301777 vs changing +0.023637. Absolute drift smaller for changing hops at all five couplings.
retry: Independently review the block estimate and sharpen the charge-preserving sector bound with defect kinetic energy.
outcome: helped
evidence: diagnostic
evaluator: Sparse binary64 ground-vector and kinetic identities, exact occupation counting through 10 sites at 06e76c196849ae88957826b4467393e36830043b
artifacts: research/five-physics-tests/hubbard/README.md and research/five-physics-tests/SHA256SUMS
branch: research-index
commit: 06e76c196849ae88957826b4467393e36830043b
pr: none
---

[Reservation](../claims/X-hubbard-local-charge.md) · [replay, attempts and raw evidence](../research/five-physics-tests/hubbard/README.md) · [environment and all five investigations](../research/five-physics-tests/README.md)

**Question and stop rule.** Count all hopping terms that change doublon number, including configurations with spectators. Reproduce both U4 controls to 1e-6 and test lower size drift at matched closed shells for local fraction. Up to 2 CPU hours and 4 GiB. Stop on failed decomposition or degenerate control and retain omissions.

**Checks and decision.** Open and periodic chains, five couplings. Three free rings omitted due to degenerate shells. O14 uses the positive invariant ground sector. Its SciPy cast warning is retained. The post-run analytic proof gives exponential suppression of the no-doublon sector and bulk liminf >= pi*(sqrt(2)-1)/4 at U=4 for the changing fraction. Exhaustive small hop counts passed. The extension awaits independent analytic review.

**Comparison.** At U4 P6 to P14 global -0.301777 vs changing +0.023637. Absolute drift smaller for changing hops at all five couplings. No stochastic standard error applies. No new official score. The linked package preserves the reproduction commands, assumptions, raw outputs and limits.

**Reopen.** Independently review the block estimate and sharpen the charge-preserving sector bound with defect kinetic energy.
