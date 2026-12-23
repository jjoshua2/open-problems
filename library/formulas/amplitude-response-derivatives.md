---
title: Energy, gradient and exact curvature for linear amplitude coefficients
origin: standard
source: umrigar-2005
models: HEG2D, HEG3D
status: checked
checked_how: Claude, 2026-12-23: gradient and Hessian agree with finite differences on random weighted data (errors 2e-9 and 3e-8). Compared with equations.py lines 12 to 45. Umrigar and Filippi Eq. 8 is the same derivative written for local energies; read through an online extract.
code: response-polynomials, constrained-amplitude-solver
experiments: E-053, E-165, V-030, V-035
added: 2026-12-23, Claude
---

At a fixed map, let $A=F\cdot a$. Per draw the log weight is linear and the energy quadratic in $a$, so one pass over the draws gives every later coefficient choice for free:

$$
l=l_0+2F\cdot a,\qquad e=e_0+M\cdot a+a^TKa,\qquad E(a)=\langle e\rangle_{w\propto e^{l}} .
$$

With $T=M+2Ka$ and $F_c=F-\langle F\rangle$,

$$
\nabla E=\langle T\rangle+2\langle(e-E)F_c\rangle,\qquad
\nabla^2E=2\langle K\rangle+2(X+X^T)+4\langle(e-E)F_cF_c^T\rangle,\quad X=\langle F_cT^T\rangle .
$$

**Symbols:** $F,M$ vectors and $K$ a positive matrix stored per draw, $l_0$ the log Jacobian, $e_0$ from [the estimator](mapped-state-energy-estimator.md) at $a=0$. Angle brackets are normalized weighted averages.

**Holds when:** the features and the map don't change. A new field or a new softening width needs a new pass.

**Watch out for:** most of our one-step solves keep only $\langle K\rangle$ as the curvature. The dropped part changed the curvature along the step by up to 15% on plain states and by more than half on some neural ones (approximation.py in HEG2D-mixed). $e$ here is the integrated-by-parts energy, so the terms don't match those of Umrigar and Filippi one by one, only the total does after averaging.

**In the code:** [evaluate and objective](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/equations.py#L7-L45), [the time derivative version](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-density/response.py#L8-L33).
