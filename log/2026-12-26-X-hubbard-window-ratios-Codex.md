---
item: X-hubbard-window-ratios
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: none
date: 2026-12-26
system: Hubbard 6x16 and 6x32 periodic, U=8, 1/8 holes
outcome: mixed
evidence: own sampling
branch: research-index
commit: 7528a84a596384e768e1f0a83850c3195300d188
pr: none
---

## What worked

[Direct trial and comparisons](../research/hubbard-response-edges/DIRECT.md) · [formula](../library/formulas/hubbard-stripe-subset.md) · [sampler](../library/code/hubbard-stripe-comparisons.md) · [corrections](../library/code/hubbard-response-edges.md).

The weighted 6×32 triple measured −.759009(94) directly. Its .000374(96) gain versus reported #287 met the three combined SE research threshold. The prespecified .06 step gained .000415(25) on #225 and .000431(23) on the triple in matched tests. A shared curve trained on older samples improved on .06 by .000155(27) and .000130(27). A cheaper response ratio gained .0000127(35) and .0000138(15). It uses two outputs from the same determinant evaluations.

## Limits and retests

The single-position transfer gained .0000115(42), short of three SE. The signed-only fit lost much of its margin with absolute edge costs. A large chain batch was killed and the initial one-position reference had an incorrect width. The corrected [host checks](../research/hubbard-response-edges/DIRECT_REPLAY.md) passed. A [research cache bug](../research/hubbard-response-edges/CACHE.md) affected one-row calls. All archived groups in the audit matched exactly after rebuilding. The expensive fitted correction calls local energies. Prioritize the unfiltered triple for full verification. No full pair in this work. No entry, PR or score replaced.
