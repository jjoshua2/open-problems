---
title: Separate the direction and size of a transferred scalar step
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex checked signed sums and kinetic cross terms for eight matched cells. On the seven targets the bounded mean quarter-step losses differed from the R0 predictions by 0.0010 ± 0.0015 and −0.0015 ± 0.0015 microhartree per electron in fluid and crystal on R1, 2026-12-27.
code: transfer-step-test
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

Take a normalized signed average $[f]=\langle We^{2A}f\rangle/\langle We^{2A}\rangle$ on draws from a frozen Refit state $R$. Here $W$ is the signed projection weight or one for direct fluids. Log envelope increments $A$ from Refit to the parent D and $u$ from D to [Transfer](fourier-increment-transfer.md) must be smooth, real and translation invariant. For $F_t=R e^{A+tu}$ with dimensionless step $t$ and nonzero projected norms, [integration by parts](reweighted-energy-identity.md) gives

$$
E(t)=\frac{[e^{2tu}(h+t\ell+t^2q)]}{[e^{2tu}]},
\qquad h=E_R+K|\nabla A|^2,\quad
\ell=2K\nabla A\cdot\nabla u,\quad q=K|\nabla u|^2.
$$

$E_R$ is the Refit local energy, averaged over the two translated endpoints for the crystal. For $N$ electrons use scaled coordinates in $r_s$ bohr and $K=10^6/(2Nr_s^2)$ for µHa/e. This expression applies to the integrated energy for fixed nodes.

With $x=2(u-[u])$ the denominator has no linear term after centering the exponent. Expanding numerator and denominator gives $E(t)=E(0)+at+bt^2+O(t^3)$, with

$$
a=[\ell+x(h-[h])],\qquad b=[q+x\ell+x^2(h-[h])/2].
$$

Equivalently subtract any constant in $x$ and include $-[x]a$ in $b$. Thus $[q]$ alone misses the change in the sampling law.

A different diagnostic uses finite costs $o=(E(1)-E(-1))/2$ and $c=(E(1)+E(-1))/2-E(0)$. Both full steps cost energy when $c>|o|$. They can contain higher derivatives. Predict the quarter-step saving $E(0)-E(1/4)$ with either $-a/4-b/16$ or $-o/4-c/16$. [Implementation and ratio derivatives](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mirror.py#L51-L151), [test design](../code/transfer-step-test.md).

**Other problems** (our inference). Reuse in HEG3D with a smooth scalar step and a signed translation estimator of adequate overlap. Changes to nodes require separate treatment.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
