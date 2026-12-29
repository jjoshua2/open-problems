---
title: Weak tests of the kinetic increment of a periodic amplitude
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-29. Direct and gradient-guide samples, 32 jobs with signed crystal projection, three moment tests.
code: projected-origin-mixture
experiments: Q-06
experiment_log: X-heg-range-direct
carries_to: HEG3D
carry_tried: no
added: 2026-12-29, Codex
---

Let $U$ be a smooth translation-invariant periodic addition to the log amplitude. For energies in µHa per electron with coordinates divided by $r_s$, write $K=500000/(Nr_s^2)$ and $P=K|\nabla U|^2$. At displacements used in a real translation projection, write $\rho$ for the signed product of the new amplitudes at the two endpoints. Let $E$ and $E_0$ be the new and old local energies, each averaged over the two endpoints. Then

$$
\rho R=-K\,{\rm div}(\rho\nabla U),\qquad R=E-E_0-P.
$$

The derivative acts simultaneously on both endpoints at fixed displacement. Periodic integration by parts gives $\langle h(U)R-h'(U)P\rangle_\rho=0$. Use $h=1,U,\exp(-2U)$. The last test reverses the amplitude change. These tests leave simple gradient poles at regular zeros, while a direct squared-score kinetic check on a single determinant has a double pole. For the unprojected fluid, take coincident endpoints.

[Tests](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/inspect12.py) and [diagnostics](https://github.com/jjoshua2/open-problems/blob/4abf70a0f6538066bc06f7b5b5a8aecd8b646c5a/research/heg-periodic-fields/range12/direct.md) show that a start split or a weak moment can fail on an individual job even with a quiet pooled estimate. The tests do not establish equilibration.
