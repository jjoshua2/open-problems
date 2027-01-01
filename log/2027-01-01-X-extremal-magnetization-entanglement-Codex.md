---
item: X-extremal-magnetization-entanglement
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: 0cb5bd6be6506e601accf6094ea8b531851ab267
system: Spin114 Heisenberg chains, rectangular and tilted square samples through 8192 sites plus generic connected bipartite spin graphs
method: Project product cuts to extremal occupied magnetization, partial transpose two-row minor and charge-block rank, literal graph verification
prior: X-spin-chains-tfi-and-local-phonons and Spin114
baseline: cc3cd875 small-chain field and two 200-site zero-field results, no general field entanglement claim
control: Two independent archived literal graph streams, P8 control and independent Bell protocol and extremal-sector review
comparison: All-field proof for connected bipartite antiferromagnets below saturation and O200 floor up 1/800 per site
retry: Quantify a success or Schmidt-tail guarantee under small nonzero energy errors
outcome: helped
evidence: certificate
evaluator: Separate AI reviews and integer and rational checks at 1a14789a6a699241f84957367ecb408f0323f290, pin 70050a3a for supplemental square geometry only
artifacts: research/bipartite-cuts/SHA256SUMS and research/bipartite-cuts/replay.sh
branch: research-index
commit: 1a14789a6a699241f84957367ecb408f0323f290
pr: none
---

[Reservation](../claims/X-extremal-magnetization-entanglement.md) · [Pinned evidence](https://github.com/jjoshua2/open-problems/tree/1a14789a6a699241f84957367ecb408f0323f290/research/bipartite-cuts) · [Formulas](../library/formulas/bipartite-fields-and-transfers.md)

Linux CPU, exact certificates, no Monte Carlo or stochastic error. Gain counts leaderboard records. Twenty CPU minutes budget. Whole-package replay 10.48 seconds wall and 10.44 CPU seconds, including both claims. Separate proposal and review costs are not all metered.

| Attempt | Decision | Evidence |
|---|---|---|
| Field test | Fixed-sector Marshall positivity implies a nonzero triangular minor at every cut for the least occupied charge. No assumption on the size of a magnetization jump survives. | [Theorem](../research/bipartite-cuts/RESULT.md) |
| Mixtures and postselection | Every decomposition stays in the ground space. Projecting spectators at the minimum occupied charge gives a negative partial transpose minor and a strictly positive two-copy Bell success probability. | [Independent review](../research/bipartite-cuts/REVIEW.md). No uniform probability bound or assertion about an unconditioned pair. |
| Literal transfer | Matched both archived graph sets on 21 eligible Spin114 instances covering 19,586 sites, plus P8 control. Rejected 23 graphs containing triangles. | [Table](../research/bipartite-cuts/independent.csv). Separate replay 1.29 CPU seconds. |
| O200 | Strict negative closure expectation in the open singlet transfers the periodic lower without seam loss. Improves by exactly 1 raw, or 1/800 J/site. | No change to the upper or record. |
