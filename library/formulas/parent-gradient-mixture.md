---
title: Kinetic balance of a new amplitude under a parent gradient guide
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Discrete two-site root and derivative, eight triple-source groups at 128/31 and 128/32, independent paths per sampler.
code: three-source-kinetic-audit
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

Use two direct samplers with combined fixed fraction D and one guided sampler of fraction 1−D. Their target densities are p and pF/Z, $Z=E_p F$, and brackets denote the mixture. The guided target uses $F=1+q_0/(3N)$, where $q_0$ is the squared log gradient **before** a smooth amplitude change. Fit the positive normalizer with

$$
 u=\frac{DZ}{DZ+(1-D)F},\quad \langle u\rangle=D,\quad
 \hat A=\langle uA\rangle/D,\quad h=\langle u(1-u)\rangle .
$$

For the fitted scalar amplitude with log correction J the kinetic check is $B=T-K|\nabla\log|\psi_0|+\nabla J|^2$ rather than an expression using F alone. The residual is an observable. The normalizer does not determine it. The derivative with respect to empirical mass gives

$$
 I_A=\frac{u(A-\hat A)}{D}
 -\frac{u-D}{h}\frac{\langle u(1-u)(A-\hat A)\rangle}{D}.
$$

Use this for within-sampler autocorrelation. Refit the root after deleting a chain at fixed mass per source. Keeping B free also works for unequal sample counts when the sampling fractions and deletion weights are consistent. The regularization of B near nodes requires the singular log gradient to be present in F. A change of nodes would require another argument.

[Two-law case](kinetic-normalization-bridge.md) · [Derivation and limitations](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/fresh-diagnostics.md) · [Tests](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/data/widebalance.json). Use outside these polarized HEG states is a proposal.
