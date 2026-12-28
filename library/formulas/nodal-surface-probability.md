---
title: A nodal surface coefficient from the two tails of the log gradient
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Tested five thresholds and held-out threshold forecasts. The finite-threshold correction and size rule were inconclusive.
code: paired-guide-normalization
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

For a real simple zero, normal distance d in scaled configuration space gives $\psi\simeq d\,\partial_n\psi$. With $x=|\nabla\log|\psi||^2/N$ and $p\propto\psi^2$ one obtains

$$
 H(s)=s^{3/2}P_p(x>s)\to
 C_N=\frac{2}{3N^{3/2}}
 \frac{\int_{\psi=0}|\partial_n\psi|^2\,dS}{\int \psi^2\,dX}.
$$

Integrate over both sides of the nodal surface, assuming finite integrals and negligible competing singularities. The gradient guide changes the occupancy exponent to $-1/2$. Define $D(s)=\sqrt{s}\,\mathbb E_p[x1_{x>s}]/3$. If $H(s)=C_N(1+b/s+o(1/s))$, then $D(s)=C_N(1+5b/(9s)+o(1/s))$ by integrating the tail. A working extrapolation is $H(t)\simeq H(s)+\frac94(1-s/t)(D(s)-H(s))$. A further assumption that the surface integral per norm grows as N gives an inverse square-root size law. Neither auxiliary assumption is established.

[Proof and forecast design](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/nodal.md) · [code](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/nodal.py) · [test residuals](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/kinetic.md). For real simple zeros in other dimensions the same normal-coordinate argument is our inference. Complex vortices require a different codimension.
