---
title: Exchange-resolved Hubbard shells and two-hop paths
origin: standard
source:
models: Hubbard
status: derived
checked_how: exact small sectors, numerical enumeration and independent site-basis operator construction
code: hubbard-shell-amplitudes
experiments: E-131
carries_to: tJ
carry_tried: no
added: 2026-12-25, Codex
---

Write $H=T+UD$. Split hopping by the change in double occupancy $D$ so that $[D,T_a]=aT_a$ for $a=-1,0,+1$. Retain the simultaneous span of $I,D,D^2,T_a,DT_a,T_aT_b$ acting on all products in the tied shell. The hopping decomposition is [established](https://doi.org/10.1103/PhysRevB.37.9753). The finite-cell comparison of this particular candidate span to the index's existing recipes is the experiment.

For $p=e^{-gD}\phi$ and $T\phi=E_f\phi$, the rightmost $T_0$ obeys
$$
T_0 p=E_f p-e^{-g}T_+p-e^gT_-p.
$$
This permits the 13-direction implementation for each product in [manifold.py](../../research/hubbard-shell-sectors/manifold.py). Arbitrary interacting parents generally require all 18 directions. For t-J, D is already projected out and the split would have to change.
