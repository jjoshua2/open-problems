---
item: X-hubbard-shell-sectors
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: 0.057% on 6x16 and 0.050% on 6x32 (paired screen)
date: 2026-12-26
system: Hubbard, periodic 6x16 and 6x32, 42+42 and 84+84 electrons, 1/8 holes, U=8
outcome: mixed
evidence: reweighted
branch: research-index (research/hubbard-response-edges)
commit: e4810ec16217b993a6eaef5b83755eef0f7c7d14
pr: none. #225 and #287 unchanged
---

[Study and replay](../research/hubbard-response-edges/README.md) · [Proof](../research/hubbard-response-edges/THEORY.md) · [All estimates](../research/hubbard-response-edges/estimates.csv) · [Earlier finite results](2026-12-25-X-hubbard-shell-sectors-Codex.md)

The free tie persists as a projection onto eight mixed modes of the trained determinants. A fixed step along their common rotation gave inconclusive changes on both cells. Multiplying the full response state by 1 − 0.06 tanh((total local energy − total reference)/1.5) reduced the energy. One uniformly selected signed edge per two parent draws estimated the change in the kinetic term. This was a CPU research screen.

| Gain in millionths of t/site | 6×16 vs shift-summed #225 | 6×32 vs single #287 |
|---|---:|---:|
| Primary step on seed 735 | 437 ± 53 | 356 ± 53 |
| Independent repeat on 791 | 426 ± 58 | 396 ± 84 |
| Pooled step of 0.06 | **432 ± 39** | **376 ± 49** |
| Pooled step of 0.12 | 680 ± 115 | 366 ± 133 |
| Common orbital tilt | 41 ± 28 | −41 ± 28 |
| Fit to 22 inexpensive features | −6 ± 6 | −22 ± 13 |

Each holdout had 20 independent chains, 32 draws per chain. The primary step succeeded on both seeds, even with absolute hopping penalties. The larger step lost that conservative margin. Strong cancellations and rare large local energies remain concerns. The scripts retained all draws. On 165 small cells at two starting states per case, the edge identity matched direct evaluation to within 5.4e-15 per site.

The smaller safe step in the proof and the two measured steps are separate. Full scoring of the filtered state would require computing a local energy for each connected configuration. No verifier pair or record is claimed. The replay and a deterministic reference are available. The [two-position alternative](../research/hubbard-response-edges/TWO.md) targets scoring cost.

### More practical 6×32 candidate

With the unchanged #287 parameters, summing **two adjacent** stripe positions gained 179(41) and 181(47) millionths on the two additional translation tests. Pooled gain 179(31). The first and second halves agreed. All eight gave 427(98) pooled, but only 2.76 SE on seed 735. The adjacent pair is the first choice for full scoring. This is a separate candidate, selected from 701 after the first experiment. Both tests reuse the primary holdout configurations. Do not add gains. [Frozen implementation and archive](https://github.com/jjoshua2/open-problems/tree/50cf5e00af58e0b854b73fd7415880846e62e6e9/research/hubbard-response-edges).

### Scoring cost

[Grouped kernel and checks](../research/hubbard-response-edges/GROUPED.md). A majority over 17 distinct nearest-neighbor hops recovers the parent in this model. On the same 920-row batch, matrix rebuilds dropped from 128 to 5 per translated copy. A one-thread comparison took 3.186 and 0.305 CPU seconds. Every phase matched and the largest log-magnitude difference was below 9.2e-12. The same kernel passed the four-parent 6×16 energy check. The timing is specific to this batch. Use the grouped implementation first for the 6×32 verification pair.

The research verifier passed [128 inputs on the original pair](../research/hubbard-response-edges/logpsi.json) and [192 connected rows on the optimized pair](../research/hubbard-response-edges/logpsi-grouped.json), both with zero phase discrepancy. Full energy measurements remain open.
