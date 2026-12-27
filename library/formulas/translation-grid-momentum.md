---
title: Residual center-of-mass energy after a finite translation average
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-26. Identity grid reproduced the 91/40 pilot. Compared 5 by 5 shifts and continuous averaging on the same 12 test chains.
code: gamma-crystal-translations
experiments:
experiment_log: X-heg91-gamma
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

Let $f(x)$ be a real pinned wavefunction of $N$ electrons with positions $x_i$ in units of $r_s$ bohr. The rows of $C$ generate periods of the **signed** state under a common translation $u$. Write $T_u f(x)=f(x_1+u,\ldots,x_N+u)$. For a positive integer $k$,

$$
P_k=\frac1{k^2}\sum_{a,b=0}^{k-1} T_{(a,b)C/k}.
$$

This is an orthogonal projector because the shifts form a subgroup modulo $C$. For a Fourier component with translation phase $\exp[2\pi i(m_1 a+m_2 b)/k]$, the two geometric sums retain exactly the modes with both integers $m_1,m_2$ divisible by $k$. These include nonzero momentum. The [continuous average](translation-projected-energy.md) keeps only $m=(0,0)$.

To diagnose the surviving motion, use the [signed kinetic estimator](signed-kinetic-controls.md) with the gradient restricted to uniform displacements. For endpoint configurations shifted by $-u/2,+u/2$, write $g_\pm=\sum_i\nabla_{x_i}\log|f_\pm|$ and let $w$ be the [bounded signed product weight](bounded-translation-anchors.md) with proposal density relative to uniform **grid** measure. With $K=5\times10^5/(Nr_s^2)$ the center-of-mass kinetic energy in µHa/e is

$$
 T_{\rm cm}(P_k f)=\frac{K}{N}
 \frac{\mathbb E[w\,g_-\cdot g_+]}{\mathbb E[w]}.
$$

The factor $1/N$ normalizes the uniform coordinate direction. This follows by integrating the uniform second derivative by parts, assuming nonzero projected norm. A signed sample estimate may fluctuate below zero. The projected energy gain can differ from the removed center-of-mass energy because the relative-coordinate density also changes.

On the 91-electron polarized triangular Gamma crystal at $r_s=40$, primitive shifts permute 91 sites in odd cycles and preserve the sign. In research sampling, [grid 5](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/shiftg91testCg5.json) left $1.499\pm0.040$ µHa/e of center-of-mass motion. [Continuous shifts](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/data/shiftg91testCg0.json) gave $0.029\pm0.033$ on the same pinned C bank. See the [grid normalization and kinetic product](https://github.com/jjoshua2/open-problems/blob/2eb75583d20239cc8556329c6b9fc2a7f81719ea/research/heg-periodic-fields/gamma91/shift91.py#L13-L48) and [replay](../code/gamma-crystal-translations.md).

**Other problems** (our inference). For HEG3D use three sums and recheck all signed generators before folding the cell.

[Experiment X-heg91-gamma](../../log/2026-12-27-X-heg91-gamma-Codex.md).
