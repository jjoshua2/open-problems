---
title: Changing double occupancy with spectator pairs present
origin: ours
source: 
models: Hubbard
status: derived
checked_how: Codex, 2027-01-01 UTC. Kinetic projection and parity split on 57 cases. Multiplicity counts through 10 sites
code:
experiments:
carries_to:
carry_tried: no
added: 2027-01-01, Codex
---

For hopping K with the minus sign included, double occupancy count D and ground energy E in an even half-filled chain,

$$
f_{\rm change}=\langle[D,[D,K]]\rangle/\langle K\rangle,\qquad
f_0=2E\Pr(D=0)/\langle K\rangle .
$$

Each hop changes D by zero or one in absolute value. Its squared change selects the changing hops including spectator pairs. The second expression requires the whole chain to have zero double occupancy on one side of the matrix element. The [separate sector bounds](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/hubbard/README.md) explain their different behavior at fixed finite repulsion. The [small enumeration](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/hubbard/bounds.py) checks multiplicities. The analytic extension awaits independent review.

[Derivation and replay](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/hubbard/README.md) · [X-hubbard-local-charge](../../log/2027-01-01-X-hubbard-local-charge-Codex.md)
