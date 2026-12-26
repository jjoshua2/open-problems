---
item: X-hubbard-stripe-cost
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: periodic 6×16 and 6×32 Hubbard, U = 8, 1/8 holes
outcome: mixed
evidence: reweighted
branch: research-index
commit: 75c93807e603e72f135aa330da535bb5db716817
pr: none
---

**Test** [Plan](../research/hubbard-response-edges/BRIDGE_DESIGN.md) for charge-response and stripe combinations. Test the same wavefunctions with less memory, fit simple local motifs on older data, and see which component energies the step needs. [Methods](../library/formulas/hubbard-stripe-subset.md), [step](../library/ideas/hubbard-bounded-step.md), [sampling code](../library/code/hubbard-stripe-comparisons.md) and [host](../library/code/hubbard-response-edges.md).

**Result** [Positive matched gains](../research/hubbard-response-edges/BRIDGE.md) in t/site. The 6×32 triple gained .000217(28) over a single position. Eight over three gained .000053(39), missing the prespecified gate. With the mixed step the triple gained .000837(76) over one unfiltered position. The fitted step on 6×16 eight gained .000531(68) then .000511(88). On the diagnostic pool, eight beat four even by .000055(4).

**Limits** The stronger ratio missed transfer. The first 6×16 reference was 3.26 combined SE above the PR. A repeat with a different seed and longer warm-up was 0.10 SE below. Keep both. The local-count multiplier was inconclusive. [Host checks and timing](../research/hubbard-response-edges/BRIDGE_REPLAY.md) cover two killed memory tests and the successful reduced-memory runs. Four isolated amplitude checks passed. No full pair was run. Time projections exceeded the default limit.

**Next use** The reduced-memory triple is a practical target on a faster machine. Selective component energies saved time on the mixed eight-position state but the full triple was cheaper. The archive contains screening evidence. Neither #225 nor #287 nor the record tables changed.
