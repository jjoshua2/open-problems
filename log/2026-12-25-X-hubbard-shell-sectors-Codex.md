---
item: X-hubbard-shell-sectors
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: none
date: 2026-12-25
system: balanced Hubbard, 55 finite graph/filling choices at U=4,8,12 and exact 3x3 periodic 2+2 at every repulsive U
outcome: mixed
evidence: research only
branch: research-index (research/hubbard-shell-sectors)
commit: 1c366f6d6e68ba8706e8fb5f8af6f7cbaca976f0
pr: none
---

## Why E-131 stopped improving the state

A direct [sector proof](../research/hubbard-shell-sectors/PROOF.md) gives one crossing from a zero-momentum singlet to a corner-momentum triplet on the periodic 3×3 Hubbard cell with four electrons. It lies between U/t = 3.74269746901 and 3.74269746902. At U/t = 8 the even-sector floor is 0.00432584 t/site above the unrestricted ground energy. The 0.026 in [the original tracker §7.4](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) is a finite-step error. From an odd exchange combination the eight-step error is 0.0000006104 t/site. Exact integer checks and a second site-basis construction pass. Separate human or agent audit remains open.

## Transfer tests

[Methods and tables](../research/hubbard-shell-sectors/README.md). Of 84 held-out cases, all 15 with a strictly lower odd exchange sector had a partially filled tied free shell. A variance-only predictor estimated two-step errors to within a factor two on 43/84. Adding the tie flag reached 63/84. Orbitals at interacting coupling need their own check.

Keeping all tied products removed a median 98.2% of the single-parent two-step error in 36 tied cases. Grouping hops by the change in D beat the best individual product with six steps in 34/36 when all tied products were kept. Four ordinary steps with that same full shell beat the grouped two-hop method in 34/36. On one restricted product the proposed path split alone missed the planned 20% median threshold, reaching 19.27%. Costs were unequal.

For E-345, a positive optimized Gutzwiller reweighting of the same U=2 state preserved signs and zeros while shrinking the switched factor's marginal gain on 75/84. The sign-only interpretation needs qualification. This comparison changes the amplitudes and weights.

This study covers matrix timings and the free kinetic spectrum at production sizes. See the [amplitude evaluator and handoff](../research/hubbard-shell-sectors/NEXT.md) and the [follow-up design on the trained checkpoints](../research/hubbard-response-edges/DESIGN.md). No leaderboard states changed.
