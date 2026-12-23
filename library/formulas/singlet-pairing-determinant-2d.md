---
title: One pairing determinant instead of two Slater determinants
origin: standard
source:
models: HEG2D
status: checked
checked_how: Claude, 2026-12-23: with the extra shells and the Gaussian set to zero the code equals the product of the two Slater determinants times 2^12 for 26 electrons, to 1e-13, sign included
code: pairing-and-flow-state-2d, gated-angular-upgrade-states
experiments: E-095, V-070, E-092, V-098, E-125
added: 2026-12-23, Claude
---

$$
\det_{ij}G(y_i^\uparrow-y_j^\downarrow),\qquad
G(q)=\sum_{k\ \mathrm{occ}}\cos k\cdot q+\sum_{s=1}^{6}\alpha_s\sum_{k\in s}\cos k\cdot q+\beta\,e^{-r_{per}^2(q)/2r_s^2},\qquad
r_{per}^2=\frac{L^2}{\pi^2}\sum_a\sin^2\frac{\pi q_a}L
$$

**Symbols:** $y$ backflow coordinates, sums over both signs of $k$, $s$ the first six empty shells. Seven extra numbers.

**Slater limit:** $\alpha=\beta=0$ gives $\det G=2^{(N_\uparrow-1)}\det\Phi_\uparrow\det\Phi_\downarrow$. Subtract $(N_\uparrow-1)\ln2$ if you compare log amplitudes. The code of [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) does not subtract it, which is harmless.

**Holds when:** $N_\uparrow=N_\downarrow$ with the same closed shell. $G$ even in $q$ makes the state a spin singlet as far as the determinant goes.

**What it can do:** move the nodes. A small $\alpha$ of either sign does that at first order. The fitted $\alpha$ are below 0.05 while $\beta$ is $-2.2$ (26 electrons, $r_s=20$), so most of the change is a short-range hole in the pair function.

**The 3D version** has three empty shells and no Gaussian, see [moved-node-backflow-and-pairing](moved-node-backflow-and-pairing.md).

**In the code:** [state.py of #41](https://github.com/jjoshua2/open-problems/blob/4095a4d9d329d48fa43d557d7b7df9395f39caae/qmbl-heg2d-26b20-upgrade/state.py#L119-L126).
