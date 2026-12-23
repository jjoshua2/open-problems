---
title: Best step along one amplitude direction, and joint node and amplitude solve
origin: ours
source: toulouse-2007, umrigar-2005
models: HEG2D, HEG3D
status: derived
checked_how: Ritz step, slope and curvature along a gated path, mixed node and amplitude block and block elimination on 1D and random-matrix toys tested numerically by Claude, 2026-12-23
code: amplitude-and-node-optimizers
experiments: E-149, E-116, E-152, E-157, V-083, E-150, E-151, F-138, F-139, F-140, F-111, V-105
carries_to: Hubbard, tJ, J1J2
carry_tried: no
added: 2026-12-23, Claude
---

Current state $\psi e^{u(\lambda)}$, $O=\partial_\lambda u$, $o=O-\langle O\rangle$, $L=E_L+K|\nabla u|^2$, $J=K\nabla u\cdot\nabla O$, $s=\langle o^2\rangle$, averages with weight $e^{2u}|\psi|^2$:

$$
b=\tfrac12E'=\mathrm{cov}(O,L)+\langle J\rangle,\qquad a=K\langle|\nabla O|^2\rangle+\mathrm{cov}(o^2,L)+2\langle oJ\rangle
$$

$$
\delta=\frac{-2b}{a+\sqrt{a^2+4sb^2}},\qquad
\tfrac12E''=K\langle|\nabla O|^2\rangle+\mathrm{cov}(2o^2+\partial^2_\lambda u,L)+4\langle oJ\rangle+K\langle\nabla u\cdot\nabla\partial^2_\lambda u\rangle
$$

For nodes $t$ and amplitudes $a$ together, with quadratic model $2f^Tt+2b^Ta+t^TMt+2t^TCa+a^TGa$:

$$
t=-(M-CG^{-1}C^T)^{-1}(f-CG^{-1}b),\qquad a=-G^{-1}(b+C^Tt),\qquad C=\langle(\partial_tE_L+2\,\delta E_L\,O_t)F^T\rangle
$$

**Symbols:** $E_L$ is the parent's local energy, $K=5\times10^5/(Nr_s^2)$, $F$ the centered amplitude derivatives, $O_t$ the centered log derivatives with respect to node parameters. $M$ and $G$ need regularization.

**Holds when:** $\delta$ is exact for the linear state $\psi e^u(1+\delta o)$. Used as a step in the nonlinear parameter it is a very good first step, one Newton step $-b/(E''/2)$ finishes it. Check positive curvature and overlap.

The full linear method, and where our joint step departs from it, is in [linear-method-joint-step](linear-method-joint-step.md).

**Alternating or joint?** Alternating sweeps converge to the joint answer at the rate of the largest eigenvalue $\rho$ of $G^{-1}C^TM^{-1}C$. The joint solve multiplies the noise in that direction by $1/(1-\rho)$, and $\rho$ was 0.82 to 0.98 on our fluids. In direct tests joint was not better on fluids and slightly better on one crystal (E-152). Default: alternate, or cap $\rho$ at 0.85 and solve directly (E-157). Adding energy-weighted curvature or a full generalized eigenproblem gave nothing measurable (F-138, F-139).

**In the code:** scalar path [lowq/coeff.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lowq/coeff.py#L24-L50), joint step [joint/coupled.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/joint/coupled.py#L12-L56), capped sweeps [cycles/iterate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/cycles/iterate.py), shrinkage [spectra/canonical.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/spectra/canonical.py).

**Other problems** (our inference, not tested): replace the kinetic matrix by the covariance matrix of the log derivatives.
