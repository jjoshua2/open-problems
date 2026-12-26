---
item: X-hubbard-saturation-035
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: 0.4
gain: none
date: 2026-12-26
system: periodic Hubbard 4×3, six electrons, both diagonals, nearest hopping one
outcome: helped
evidence: research only
branch: research-index
commit: ccb9b00983a6fd3bb62133790f2c463259b5fd8a
pr: none
---

**Question** Could a zero-residual mistake in the spin search reveal the real threshold?

**Result** At p = −.35 the spins are 0, 2 and 3 with crossings at 3.07082361282364… and 6.06429593834299…. The [full saturation threshold](../research/hubbard-response-edges/SATURATION.md) is strictly increasing and strictly convex on [−.35,−.30]. At p = −.325 linear interpolation misses by .49859. A rational formula gives width 10⁻¹⁴ uniformly.

**Checks** All 69 integer Gram tests, 192 polynomial signs and a 48,400-coordinate audit passed. The earlier [six-hop trial](../research/hubbard-response-edges/RIVAL.md) supplied just an exclusion. [Formula](../library/formulas/hubbard-sector-exclusion.md), [error diagnosis](../library/formulas/hubbard-spin-error-floor.md) and [code](../library/code/hubbard-spin-certificates.md).

**Reason** After excluding other sectors by fixed hyperplane tests, an interpolated vector and a single spectral gap suffice. The vector need not be exact.

**Limits** The lower-spin transition curve between endpoint hoppings remains open. No bulk inference or leaderboard change.
