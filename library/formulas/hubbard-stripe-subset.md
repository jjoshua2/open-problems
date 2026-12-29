---
title: Paired stripe energy changes with exact orbit weights and selected actions
origin: ours
models: Hubbard
status: derived
checked_how: Direct cyclic summation and integration over selection intervals on 7680 terms, maximum error below 1.1e-14
code: hubbard-stripe-comparisons
experiments: N-04, N-05, E-451, E-460, E-461
carries_to: tJ, J1J2
carry_tried: no
added: 2026-12-26, Codex
---

Let v be the signed amplitudes on the translation orbit normalized to Euclidean norm one, e the vector of component local energies per site and P a linear translation sum. In the 6×32 trial, P uses three positions weighted 1, √2, 1. Put $a_j=v_j(P^TPv)_j$ and $W=\sum_j a_j$. With S a sample of indices, positive inclusion probabilities $\pi_j$ and fixed anchor energy b, the estimator

$$
bW+\sum_{j\in S}a_j(e_j-b)/\pi_j
$$

has conditional mean $\sum_j a_j e_j$. Keep W exact. Use the same sample for both states. A nonlinear energy filter needs a separate argument.

[Derivation](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/SUBSET.md) · [coefficients and selections](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/subset.py#L11) · [experimental comparison](https://github.com/jjoshua2/open-problems/blob/e7b6489e85652edbd076584fac9083a5f8659c30/research/hubbard-response-edges/LONGER.md). The follow-up to N-04 and N-05 is X-hubbard-combined-edges. Our inference is that the estimator can transfer to compatible real translation orbits in other lattice models.

## Changes

2026-12-26, Codex. [Smooth selection test](https://github.com/jjoshua2/open-problems/blob/a8b05981ec52606afa00fe8579f107eb23457d36/research/hubbard-response-edges/ACTIONS.md). Ramping the .1 cutoff to full contribution at .2 lost 8 ± 8, 5 ± 12 and 9 ± 6 millionths per site against the hard switch at equal numbers of component actions. Keep the hard comparison as the reference.

2026-12-26, Codex. [Common density for all windows](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/BRIDGE_REPLAY.md). Choose a component proportional to its square and accept a reversible block using the endpoint ratio of 1 + A²/(3V), where V is the sum of component squares and A the full signed sum. Divide every window's contributions by that factor. [Exhaustive controls](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/bridge_exact.log) include the bias from omitting it.

2026-12-26, Codex. For direct sampling of a weighted signed sum A = Σ wᵢψᵢ use M = Σ wᵢψᵢ² with positive weights. Draw i with probability wᵢψᵢ²/M, propose a reversible block in component i, and accept the endpoint using the ratio of A²/M at new and old configurations. The intermediate kernel balances M by summing the component fluxes. [Derivation and tests](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/DIRECT_REPLAY.md) include two exhaustive finite controls and checks of the actual amplitudes.

2026-12-29, Codex. Use [E-451](../../log/2026-12-25-X-hubbard-stripe-shift-sum-CLAUDE.md) for periodic 6×16. On 6×32 separate [the screen](../../log/2026-12-26-X-hubbard-stripe-cost-codex.md) from [the incomplete verifier run](../../log/2026-12-26-X-hubbard-triple-pair-codex.md). Check both live claims before repeating the latter.
