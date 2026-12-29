---
title: Two radial scales at the same center in a rotational invariant
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-29. Explicit complex reference, same-range and short-range subsets, stencils and independent held-out contrasts.
code: coupled-angular-fields
experiments: Q-06
experiment_log: X-heg-range-direct
carries_to: HEG3D
carry_tried: no
added: 2026-12-29, Codex
---

Use [saturated local moments](saturated-local-moments.md) with a range index s. Scale the dimensionless squared distance by $s^{-2}$ and the uniform 2D background by $s^2$. For two windows 1 and s take the real part of products of two to four fields with zero total angular index. Identify conjugates, but keep the range in each slot. Retain both earlier 597-term sets. Mixed includes 866 new products with both scales present. Use all three radial orders for pairs, total order at most one for triples and zero for quadruples.

The [trace formula](moment-product-trace.md) uses the cross-gradient between a field from each range, including terms on a common edge. Let $G$ be the gradient-price Gram of the two separate pre-cap steps in µHa per electron. The shorter direction's residual after removing the original has price $G_{22}-G_{21}^2/G_{11}$. This measures distinctness only to linear order. Test finite gains separately. [Matched results](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/matched.md) at $r_s=32$ give an extra fluid gain .767 ± .010 at 64 and .759 ± .010 at 128 using .72 instead of a refitted second scale 1. Reoptimized lengths and damping require a new test.
