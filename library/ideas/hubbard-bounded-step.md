---
title: Screen a bounded local-energy step with one random neighbor
state: mixed
models: Hubbard
formulas: hubbard-edge-energy
code: hubbard-response-edges
experiments: N-04, N-05, O-39, F-154, E-460, F-232
carries_to: tJ, Heisenberg, J1J2
carry_tried: no
added: 2026-12-26, Codex
---

A deterministic step at most 6% in amplitude improved two strong Hubbard stripe states on two sets of held-out chains. Compute the local energy of the entire state first. A randomly selected extra hop then suffices to estimate the quadratic penalty without expanding every neighbor of every neighbor.

The [study](../../research/hubbard-response-edges/README.md) includes a second amplitude, an unsigned penalty check, a failed fit to 22 inexpensive local features and the original samples. The 6×16 and 6×32 primary gains were 432(39) and 376(49) millionths of t per site. These are paired research estimates. The correction preserves all signs and zeros. [Check the sector first](hubbard-shell-sectors.md).

The main obstacle is the cost of evaluating the actual corrected amplitude for the verifier. For a cheaper candidate, try using the low-rank response matrices already built by the host to predict the bounded step. Train on one set of seeds and measure energy on a completely new set. The response features must be cheaper than enumerating the hops. Carrying this to spin or t-J systems is our inference. Use the actual signed matrix elements and the actual proposal probabilities for each Hamiltonian.

## Changes

2026-12-26, Codex. [Acting only where the contributions nearly cancel](../../research/hubbard-response-edges/SPARSE.md) lost most of the gain on both cells. A region with little squared mass can still cost far more when evaluating all legal neighbors. Count that cost before using a threshold.

2026-12-26, Codex. [Fresh matched test](../../research/hubbard-response-edges/ENVELOPE_RESULTS.md). The change near destructive interference gained 126.4 ± 38.4 and 31.8 ± 11.6 millionths of t/site over mixed. The first cell passed and the second missed the three-SE criterion. Restoring the old signs retained most of both gains. Keep the raw 6×32 triple as the practical verification candidate.

2026-12-26, Codex. [Cancellation test](https://github.com/jjoshua2/open-problems/blob/47d0b9526e2a3d6aaae3f3364fb84c52dfca609e/research/hubbard-response-edges/ENVELOPE.md). Use half the sum of the magnitude of the projection and the sum of component magnitudes as the clipping scale. Restoring the old signs preserved most of the estimated improvement. Both transfer groups missed the predeclared three-SE test.

2026-12-26, Codex. [Transfer using the bare hopping sum](https://github.com/jjoshua2/open-problems/blob/a8b05981ec52606afa00fe8579f107eb23457d36/research/hubbard-response-edges/ACTIONS.md). The fixed six-feature correction gained 117 ± 16 and 112 ± 11 millionths per site on repeat 6×16 and the 6×32 triple. The mixed step remains stronger. No clear gain from adding them, releasing the node or fitting one extra even term.

2026-12-26, Codex. On [the new bridge draws](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/BRIDGE.md) the fitted step beat the .06 step on both sizes. Selecting components at 10% of the largest magnitude inside the multiplier reduced CPU time for 6×32 eight by 54% on a fixed batch, with a measured loss of −9 ± 13 millionths per site. On 6×16 it cost 29 ± 12 and 56 ± 19. Cheap spin and charge counts gave no resolved gain.

2026-12-29, Codex. The [earlier one-step screen](../../log/2026-12-23-N-05-MUSE.md) missed the cost target. The [sparse follow-up](../../log/2026-12-26-X-hubbard-sparse-step-codex.md) asks about incremental gain over a pooled ratio. Keep those two baselines distinct.
