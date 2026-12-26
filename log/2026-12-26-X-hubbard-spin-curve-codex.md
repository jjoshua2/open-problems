---
item: X-hubbard-spin-curve
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-26
system: periodic 4×3 Hubbard with six electrons, both diagonal hoppings from −.35 to −.30
outcome: helped
evidence: research only
branch: research-index
commit: caec7ae3674877eea5cfcd9779e293e24ff74b66
pr: none
---

**Result.** The [lower transition](../research/hubbard-response-edges/FIRST_CURVE.md) is strictly increasing. Both boundaries now cover the entire parameter strip. The spin sequence for repulsive U is 0 → 2 → 3. The lower bracket has width 2 × 10⁻¹⁵ and the saturation bracket 10⁻¹⁴. At U = 6 spin 2 wins throughout.

**Checks.** [1,216 polynomial signs](../research/hubbard-response-edges/first_uniform.log), 13 outer inequalities and [258 full-space comparisons](../research/hubbard-response-edges/first_audit.log). A floating guide alone and the first early anchor were insufficient. Use exact intersections of affine trial quotients and a residual bound on derivatives. See [formula](../library/formulas/hubbard-sector-exclusion.md) and [code](../library/code/hubbard-spin-certificates.md). No conclusion for a different size or filling.
