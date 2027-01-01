---
title: Allocating a fixed-node energy change to pair gradients and their complement
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2027-01-01. Eight fresh signed banks. Full and deleted-chain sums reproduce the gradient-price gain, six and twelve quadrature points agree within 1e-7 µHa/e.
code: conditional-density-response
experiments: Q-06
experiment_log: X-heg-response33
carries_to: HEG3D
carry_tried: no
added: 2027-01-01, Codex
---

On a periodic cell let the new state be $e^F$ times the old one, with bounded smooth translation-invariant real $F$. For real twists and signed translation samples use the old local energy $E_0$ averaged at both endpoints. For new-law weights $w$, form $m_t\propto w\exp(2(t-1)F)$. Define $K=10^6/(2Nr_s^2)$ on scaled coordinates.

Choose $A$ by projecting $\nabla F$ on a fixed span of pair gradients in an independent positive calibration measure. With the [reweighted energy identity](reweighted-energy-identity.md) and differentiation of normalized ratios,

$
C(D)=-2\int_0^1\operatorname{Cov}_{m_t}(E_0,D)\,dt
     -K\langle\nabla D\cdot\nabla F\rangle_{m_1},
\qquad E_{\rm old}-E_{\rm new}=C(A)+C(F-A).
$

The covariance follows by taking the derivative of $\langle E_0\rangle_{m_t}$. Allocation is linear in $D$ and independent of the offset in $A$. It depends on the path and projection. Taking absolute weights for physical averages breaks the argument. Retain signed denominators in every chain deletion. This equality addresses the combined update only. Neither term measures the result of optimizing an isolated wavefunction.

[Derivation and scope](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/parts.md) · [Applied estimates](https://github.com/jjoshua2/open-problems/blob/fd2b88eda69bc9341508aa7c2710e8f04dd641a3/research/heg-periodic-fields/response33/parts.json) · [Experiment](../../log/2027-01-01-X-heg-response33-Codex.md)
