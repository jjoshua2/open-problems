---
title: Averaged Gauss-Newton steps, and a test for missing terms
origin: ours
source:
models: HEG2D
status: checked
checked_how: Claude, 2026-12-24. Used at 58 electrons, rs 1, where it lowered a state that plain reconfiguration could not (log of X-iterated-backflow-58-rs1-10). The curvature is an approximation that is exact only for an eigenstate
code: iterated-backflow-trainer-2d
experiments:
carries_to: HEG3D, Hchain
carry_tried: no
added: 2026-12-24, Claude
---

$$
g_i=\langle\Delta O_i\,(E_L-E)\rangle,\qquad H_{ij}=\tfrac12\langle\nabla O_i\cdot\nabla O_j\rangle,\qquad
\delta=-\Big(\bar H+\frac{\bar S+\lambda}{\tau}\Big)^{-1}\bar g,\qquad \bar g\leftarrow\bar g+\bar H\delta
$$

**Symbols:** $O_i=\partial\log|\psi|/\partial\theta_i$, $\Delta O=O-\langle O\rangle$, $S=\langle\Delta O\Delta O\rangle$, $E_L$ the local energy, all in hartree and bohr. Bars are averages over all batches so far, older ones with a weight just below 1. The last formula carries the old gradient to the new parameters.

**Where it comes from:** for real $\psi$, $\langle\Delta O_i(H-E)\Delta O_j\rangle=\tfrac12\langle\nabla O_i\cdot\nabla O_j\rangle$ when $\psi$ is an eigenstate. So the kinetic term alone gives the curvature. One random direction $v$ per sample estimates it: $H\approx\tfrac12\langle(v\cdot\nabla O)(v\cdot\nabla O)^T\rangle$, for the cost of one extra derivative.

**When it helps:** when noise, not the number of steps, sets the energy. Plain steps of size $\tau$ stay above the optimum by about $\tau\sigma^2P/4N$ ($\sigma^2$ variance of the total energy, $P$ parameters, $N$ samples per step).

**Test for missing terms:** add candidate terms with coefficient zero, project the present terms out of $g$ and $H$, choose the step on one half of the samples and judge $2\delta\cdot g+\delta^TH\delta$ on the other. It needs no Laplacian of the new terms. It ranks them well. Their real gain at rs 1 was five times the predicted one, because the old terms move too and the zeros shift.

**Holds when:** continuous coordinates. On a lattice the kinetic curvature has to be replaced by the hopping form.
