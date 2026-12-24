---
title: Two-sided energy comparison with signed momentum projection
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: Codex compared the bridge against independent direct runs with both sets of nodes sampled in Q-06 on 2026-12-23
code: signed-crystal-comparisons
experiments: Q-06
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Codex
---

Combine the [paired bridge](paired-energy-differences.md) with a [translation projector](translation-projected-energy.md). For each state $j=A,B$ evaluate the real pinned amplitude $\psi_{ji}$ at $X+i u/2$, for $i=-1,0,1$. The common translation u has density $\rho(u)$ on the same symmetry cell. Shift the sampled anchor to the corresponding coordinate using probabilities $\pi_i$ that sum to one. Put

$$
d_j=\sum_i\pi_i\psi_{ji}^2,\quad w_j=\frac{\psi_{j,-1}\psi_{j,1}}{\rho(u)d_j},
\quad b=\frac{d_B}{d_B+e^c d_A},\qquad \langle b\rangle_{\rm mix}=\tfrac12.
$$

Use equal mass from the two sampling distributions proportional to $\rho d_j$. The last equation determines c, the log ratio of the two pinned normalizations B over A. The conditional probabilities for A and B are $1-b$ and b. On the union of samples average each local energy with its own signed weights $(1-b)w_A$ or $b w_B$, dividing by the sum of those same weights. The local quantity is the potential plus the mean kinetic energy at the two endpoints in the corresponding state. The common constants cancel. The gain is $E_A-E_B$. Delete one independent chain at a time, keeping stratum masses fixed and refitting c. Small $4\langle b(1-b)\rangle_{\rm mix}$ or large signed weight tails limit precision.

The [endpoint densities and root](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/bridge.py#L10-L76) are used in the [two-cell comparison](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/compare2.py#L12-L75). For a separate normalized winding on B, retain the covariance of its cost with this gain on the B stratum. See the [combined error](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/contest.py#L10-L33). Different nodes can create new pockets that a one-bank ratio never samples. The comparison still requires adequate exploration in each stratum.

**Other problems**

Our inference for Hubbard is to sum over discrete translation offsets and use the appropriate fermion permutation signs. Complex phases need a separate treatment.
