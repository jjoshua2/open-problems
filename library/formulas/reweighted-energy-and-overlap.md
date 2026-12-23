---
title: Reweighting one state to another, and what the weight ESS says about their overlap
origin: standard
source: trail-2010
models: all
status: checked
checked_how: 2026-12-23 Claude. Energy identity tested on a 1D state with a node (agrees to 1e-9, grid error). The bound was derived here and held in 20000 random cases. ESS line compared with the code.
code:
experiments: E-167, E-168, E-169, E-061
carries_to: Hubbard, tJ, J1J2, HEG3D
carry_tried: no
added: 2026-12-23, Claude
---

Draw R from $\psi_0^2$ and score another state $\psi_1$. With $r=\psi_1/\psi_0$ and $w=r^2$,

$$
E_1=\frac{\langle w\,E_{L,1}\rangle}{\langle w\rangle},\qquad
\mathrm{ESS}=\frac{\langle w\rangle^2}{\langle w^2\rangle}\in(0,1].
$$

If $\psi_1=\psi_0e^{U}$ with real smooth U, the new local energy can be avoided:

$$
E_1=\frac{\left\langle e^{2U}\left(E_{L,0}+\tfrac12|\nabla U|^2\right)\right\rangle}{\langle e^{2U}\rangle}.
$$

**What ESS says about overlap.** For the moduli, $F=\langle|r|\rangle^2/\langle r^2\rangle$ is the squared overlap of $|\psi_0|$ and $|\psi_1|$. Always

$$
F\ \ge\ \mathrm{ESS}.
$$

Proof: Hölder with powers 3/2 and 3 gives $\langle r^2\rangle\le\langle|r|\rangle^{2/3}\langle r^4\rangle^{1/3}$. Cube it and divide. If $\log|r|$ is Gaussian with variance $s^2$, then $\mathrm{ESS}=e^{-4s^2}$ and $F=e^{-s^2}$, so $F=\mathrm{ESS}^{1/4}$.

**Symbols:** averages over $\psi_0^2$. Total energies in hartree, gradients in bohr, unit mass. Divide by N for energies per electron. In coordinates scaled by $r_s$ the gradient term is $|\nabla U|^2/(2r_s^2)$. U is a change of $\log|\psi|$, so the weight is $e^{2U}$.

**Holds when:** the second formula needs U smooth and finite at the nodes of $\psi_0$ and the same nodes in both states. The bound is about true averages. A measured ESS can look fine when rare regions were never visited. ESS here counts weights only and ignores that steps in a chain are correlated.

**Reading our gate:** we reject a comparison when ESS is below .15. A true ESS of .15 means a squared overlap of the moduli of at least .15, and about .62 if the log ratio is Gaussian. So a failed gate means the *estimate* is poor. It does not mean the two states are very different.

**In the code:** [equations.py lines 16 to 25](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-hierarchy/equations.py#L16-L25) holds energy, ESS and leave-one-chain-out values. [validate.py lines 30 to 45](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/validate.py#L30-L45) is the same for the 2D and 3D fields. To get the overlap with signs and moving nodes, use [two-trial-bridge](two-trial-bridge.md).

**Other problems** (our inference, not tested): model-independent.
