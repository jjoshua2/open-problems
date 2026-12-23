---
title: Exact first-order flow of a trial state, and the displacement it asks for
origin: ours
source: holzmann-2003, hyvarinen-2005
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: re-derived, then compared with a numerical propagation of a 1D anharmonic state. The trial with the optimal field and the divergence term is right to second order in time; without the divergence term the error is first order. The projection formula matches projection.py lines 26 to 32 and its stored output.
code: response-polynomials
experiments: V-047, F-050
added: 2026-12-23, Claude
---

With $f=\log|\Psi|$ away from nodes, fractional coordinates, and $H=-\Delta_x/(2L^2)+V$, applying $e^{-t\tau H}$ gives at $t=0$

$$
\partial_t f=-\tau V+\frac{\tau}{2L^2}\left(\Delta f+|\nabla f|^2\right).
$$

A trial that moves $x\to x+tD$ and multiplies by $e^{-t(\tau V+\kappa|D|^2)}$, with $\kappa=L^2/(2\tau)$, changes $f$ at a fixed output point by

$$
-\tau V-D\cdot\nabla f-\kappa|D|^2
=-\tau V+\frac{\tau}{2L^2}|\nabla f|^2-\kappa\,|D-D_*|^2,
\qquad D_*=-\frac{\tau}{L^2}\nabla f .
$$

So the best field at first order is $D_*$, and what is still missing is $\frac{\tau}{2L^2}\Delta f=-\tfrac12\nabla\cdot D_*$.

**Estimating the field from positions only.** For periodic fields $g_i$ and averages over $|\Psi|^2$, the least-squares projection of $D_*$ onto $\sum_i q_ig_i$ solves

$$
\sum_j\langle g_i\cdot g_j\rangle\,q_j=\frac{\tau}{2L^2}\langle\nabla\cdot g_i\rangle .
$$

The half comes from integrating by parts against $|\Psi|^2$, not $|\Psi|$.

**Symbols:** $\tau$ in inverse hartree, $L$ in bohr, $V$ total energy in hartree, $\nabla$ with respect to fractional coordinates.

**Holds when:** first order in $t$, real wavefunction, away from nodes. $D_*$ is singular at nodes, so a smooth projection can't reproduce it there. A pointwise larger right-hand side does not have to mean a lower variational energy, and in our tests the divergence term did not help (F-050).

**The two times in our notes are one mismatch.** The time read from the amplitude is 18.97. The time read from the projection along the learned field is 28.37 or, with the gradient in place of the divergence, 28.68. Both follow from the stored size ratio $\rho$ and cosine $c$ as $18.97/(\rho c)$: $\rho=0.684$, $c=0.977$ and $\rho=0.678$, $c=0.975$. They use the same draws and the same field, so [physics.md section 3.4](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md#L105-L110) is wrong to count them as two independent estimates. The factor of 1.5 between amplitude and field is real and unexplained.

**In the code:** [the projection](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-laws/projection.py#L19-L33), [the divergence test](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-balance/trace_balance.py#L4-L36).
