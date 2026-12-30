---
title: Kinetic price of a distinct-electron reciprocal triangle
origin: ours
source:
models: HEG2D
status: derived
checked_how: All 100 gradients and traces by finite differences and five triad values against research-stable 2.6.2
code: square-spectral-prices
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Let $u+v+w=0$ be three nonzero reciprocal vectors. Set $\rho(k)=\sum_j e^{ikX_j}$ with scaled Cartesian positions $X$ and $N$ electrons. Subtract the repeated-particle terms as in [density triangles](density-triangles.md).

$$
T=N^{-3/2}[\mathrm{Re}(\rho(u)\rho(v)\rho(w))-\sum_{k=u,v,w}|\rho(k)|^2+2N],\qquad
\Delta T=-(|u|^2+|v|^2+|w|^2)T.
$$

Each surviving product has three distinct particle labels, so no coordinate receives two waves. Without the subtractions this argument fails. The $u$ contribution to $\nabla_jT$ is
$$-N^{-3/2}u\,\mathrm{Im}\left[e^{iuX_j}\{\rho(v)\rho(w)-2\rho(u)^*\}\right].$$
Add both other cyclic terms. Compute the kinetic metric using the actual gradients. A large verifier slope on a normalized feature can coexist with a very small variational benefit if the kinetic coefficient is large.

[Evaluator](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/triples.py#L55-L90), [derivative check](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/data/triadfit.json) and [finite steps](https://github.com/jjoshua2/open-problems/blob/e66a764101315b8b5f78dae9884ed33360a52f68/research/heg-periodic-fields/window21/angular.md). The 3D trace follows identically. The square enumeration and energetic ranking need new tests in 3D.
