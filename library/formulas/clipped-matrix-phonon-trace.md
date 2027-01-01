---
title: Clipped matrix force and dilute planar phonon trace
origin: ours
source:
models: HEG2D
status: derived
checked_how: Conditional analytical review and separate integer FFT replay and rational enclosure on 2027-01-01
code: exact-spin-and-phonon-checks
experiments:
carries_to: Other periodic repulsive systems with a proved classical comparison and local rigidity
carry_tried: no
added: 2027-01-01, Codex
---

[Definitions, proof and matching upper](../../research/spin-phonon/phonons/THEOREM.md). Let $g,J$ be the gradient and Hessian of the scaled potential, $C$ a smooth diagonal cutoff of force and inverse-cube row sums and $M=CJC$. Use $Cp(M)^2Cg$ for pointwise descent and $Cp(M)Cg$ for integration by parts. The condition $xp(x)^2\le1$ controls the quadratic cost even at indefinite configurations. Approximate the regularized inverse square root **after** passing to the limit at fixed polynomial. Only finite moments of the clipped Hessian enter before that step.

Under the cited triangular Gaussian comparison the limiting $r_s^{-3/2}$ coefficient in the stated equality regimes is the mean trace of the square root of the triangular symbol divided by $2\pi^{3/4}$. [Integral enclosure](../../research/spin-phonon/phonons/ENCLOSURE.md). This does not bound the finite remainder. A transfer needs uniform derivatives, a summable Hessian tail, limiting local geometry and a matching trial. Three-dimensional Coulomb tails do not satisfy the same absolute summability.
