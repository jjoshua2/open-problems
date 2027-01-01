---
title: Sign gauge for charge-preserving hops on a half-filled Hubbard chain
origin: ours
source:
models: Hubbard
status: derived
checked_how: Hubbard, 2027-01-01 UTC. Local hop enumeration and sparse checks on open and periodic chains through 10 sites, in research/hubbard-preserving-defect-bound/code/verify_main.py
code: hubbard-preserving-kinetic-checks
experiments:
carries_to: Hubbard
carry_tried: no
added: 2027-01-01, Hubbard
---

On an even half-filled Hubbard chain, give each site a sign. On an even site the sign is +1 if the site is doubly occupied and -1 otherwise. On an odd site the sign is -1 if the site is empty and +1 otherwise. Let S be the diagonal operator given by the product of these signs.

Every nearest-neighbor hop that leaves the double-occupancy count D unchanged reverses S. Every hop that changes D preserves S. Therefore

$$
S K_{\rm pres} S = -K_{\rm pres}, \qquad S K_{\rm change} S = K_{\rm change}.
$$

A ground state then satisfies `<K_pres> <= 0`, because S psi has energy `E - 2 <K_pres>`.

**Symbols:** K_pres is the charge-preserving part of the hopping, including the hopping sign. K_change is the complementary part. D counts doubly occupied sites. S is diagonal with entries ±1.

**Holds when:** even L >= 4, open or periodic, half filling, nearest-neighbor hopping. The periodic seam of an even ring joins opposite parities, so the same onsite rule applies.

**In the code:** [verify_main.py](../../research/hubbard-preserving-defect-bound/code/verify_main.py) at work commit 6d1516668e5124c75a62a0447629aff3fc57e88f.

**Related counting.** Let deg_pres count directed preserving hops, and let N_dd count bonds with two defects. Then deg_pres = 4D - 2 N_dd on a periodic chain, and deg_pres = 4D - (delta_0 + delta_{L-1}) - 2 N_dd on an open chain. Also |<K_pres>| <= <deg_pres> for every real state. If a ground state has <N_dd> >= <D>/2, then |<K_pres>| <= 3 <D>. That hypothesis is not proved.

**Other problems** (our inference, not tested): the same sign split may apply to other bipartite Hubbard clusters, but the seam parity has to be checked.
