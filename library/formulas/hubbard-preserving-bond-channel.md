---
title: Bond channel weights for Hubbard preserving kinetic energy
origin: ours
source:
models: Hubbard
status: derived
checked_how: Hubbard, 2027-01-01 UTC. Local spectrum and identity residuals at most 2e-16 on O4, O6, P6, O8, P8, O10 and P10, in research/hubbard-preserving-bond-half/code/verify_bond.py
code: hubbard-preserving-bond-checks
experiments:
carries_to: Hubbard
carry_tried: no
added: 2027-01-01, Hubbard
---

On a bond of a half-filled Hubbard chain, let delta be the number of defects on the two sites. The operator delta/2 minus the local preserving hop has eigenvalues -1/2, 0, 1 and 3/2.

Write A, S, T and Z for the weights of the antisymmetric channel, the symmetric channel, the two-defect configurations and the both-singly-occupied configurations. Then the absolute bond preserving kinetic expectation is

$$
|k_b| = A - S, \qquad \delta_b = A + S + 2T.
$$

Hence |k_b| <= delta_b/2 if and only if A <= 2T + 3S.

If this holds on every bond, then |<K_pres>| <= 2 <D>, because the absolute bond contributions dominate |<K_pres>| and the bond defects sum to 4 <D> on a periodic chain and to at most 4 <D> on an open chain. On a periodic chain the bond inequality is equivalent to that global constant 2.

At U=0, delta_b = 1 and |k_b| = |2 G (1 - 4 G^2)| for the neighbor correlation G, with |G| <= 1/2. The maximum is 2/(3 sqrt(3)) < 1/2.

**Symbols:** k_b is the bond preserving kinetic expectation. delta_b is the expected defect count on the bond. A, S and T are bond reduced-density weights. G is the one-body correlation between neighboring sites. D counts double occupancies.

**Holds when:** even L >= 4, open or periodic, half filling, nearest-neighbor hopping. The U=0 statement excludes degenerate free shells.

**In the code:** [verify_bond.py](../../research/hubbard-preserving-bond-half/code/verify_bond.py) at work commit 791f0bdffce3957f02428be466bb9a347b5b6190.

**Other problems** (our inference, not tested): the same channel split may exist on other bipartite Hubbard bonds, but the seam sign has to be checked.
