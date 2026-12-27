---
title: Reweight a pinned crystal by symmetrizing auxiliary translations
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-26. Used four auxiliary shifts and compared two origin rules with an independent signed Haar estimator on a shared 12 by 96 subset. No direct sampling of either new state.
code: bragg-origin-crystal
experiments:
experiment_log: X-heg91-gamma
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

Suppose $x$ is sampled from the pinned density proportional to $|f(x)|^2$. The target amplitude $\Phi$ and observable $A$ are invariant under common translations. Choose a [moving origin](bragg-origin-stencil.md) $\theta$ and write $x=X+D u_0$ where $u_0=\theta(x)$ and $D u$ adds $u$ to each particle. Work modulo the primitive period of the signed state. If the anchor is undefined, the tested target vanishes there. All positions are scaled by $r_s$.

For fixed relative shape $X$, denote $f_j=f(X+D u_j)$. Generate $m$ extra displacements $u_1,\ldots,u_m$ independently from a normalized positive density $g$ relative to uniform primitive-cell measure. Use

$$
R=\frac{1}{m+1}\sum_{j=0}^{m}\frac{|f_j|^2}{g(u_j)},\qquad
W=\frac{|\Phi(X)|^2}{R},\qquad
\langle A\rangle_\Phi=\frac{\mathbb E[W A(X)]}{\mathbb E[W]}.
$$

**Derivation.** Start with uniform coordinate volume disintegrated into relative shape and uniform translation. Measured against $\prod_{j=0}^m g(u_j)$, the joint density of the pinned draw and offsets is proportional to $|f_0|^2/g(u_0)$. The statistic treats all offsets symmetrically. Averaging over which offset was pinned replaces that factor by $R$, which cancels. This argument requires $R>0$ almost everywhere under the target shape and auxiliary product measure. Positive-measure common zeros can spoil the identity. For the energy, $A$ is the local energy **of the target**. The common Fourier log cancels from $W$ but its derivatives still contribute to $A$.

[The sampler](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/transl91.py#L174-L233) uses a wrapped Gaussian with coordinate variance $1/(N p_0)$ and 3% uniform mass, where $p_0$ is the pinned orbital precision and $N$ the electron count. The bounded image sum has a ten-standard-deviation cutoff check. These auxiliary offsets are separate from the signed stencil nodes of $\Phi$. Weights are positive or zero and can be large. Finite ratios can be biased.

On [91/40 C](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/translg91testCr01p96a4s60000201w0.068H.json) the seven-point trial had weight ESS fraction 0.765 and a maximum relative weight of 7.38. Its energy minus the continuous projection was $-0.669\pm1.046$ µHa/e, unresolved. This comparison tests a variational alternative and cannot validate the ratio on its own. See [replay](../code/bragg-origin-crystal.md). Repeat by direct sampling of $|\Phi|^2$ before relying on a small gain.

**Other problems** (our inference). In HEG3D, first validate a three-coordinate origin, signed periods and the support condition on relative shapes.

[Experiment X-heg91-gamma](../../log/2026-12-27-X-heg91-gamma-Codex.md).
