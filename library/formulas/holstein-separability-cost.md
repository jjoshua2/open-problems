---
title: Bounding the energy lost to electron and phonon separability
origin: ours
source: 
models: Holstein
status: derived
checked_how: Codex, 2027-01-01 UTC. Independent commutator argument, exact blocks, two interval contractions and two rational meshes
code:
experiments:
carries_to:
carry_tried: no
added: 2027-01-01, Codex
---

For the half-filled spinless chain with hopping and phonon frequency set to one, let D be the thermodynamic energy per site of the best electron–phonon separable state minus the unconstrained minimum. With $g>0$, $a=1/(\sqrt 2 g)<2$,

$$
0\le D(g)\le\min\{g^2/4,\ a+a^2/(4-2a)\}.
$$

Complete the oscillator square. Commute the shifted oscillator with the local current and bound the current norm by $\sqrt 2$. A localized product state bounds the separable side. At intermediate couplings use a fixed-charge tiled block for the unconstrained upper and the archived staggered-field scalar minimum for the separable floor. The [power calculation](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/holstein/power.py) and [independent calculation](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/holstein-peer/independent.py) certify the same long-block bound. The [global bracket](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/holstein-peer/PEAK.md) uses a further argument in squared coupling. Entanglement entropy and the uniqueness of a peak remain open.

[Derivation and replay](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/holstein/README.md) · [X-holstein-cost](../../log/2027-01-01-X-holstein-cost-Codex.md)
