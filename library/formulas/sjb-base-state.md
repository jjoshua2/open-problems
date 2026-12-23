---
title: The 36-parameter Slater-Jastrow-backflow base state, term by term
origin: standard
source: patunz-2026, lopez-rios-2006, kwon-1993
models: HEG2D, HEG3D
status: checked
checked_how: Claude, 2026-12-23: read state.py and state3d.py line by line. Contact slope of the pair term, wrap across the cell, translation, exchange sign and continuity at half the cell tested numerically on about 30 of our packaged states built on it. The like-spin slope of the whole state is not 1/3 or 1/4, see below
code: patunz-qmbl-heg2d, patunz-sr-trainer, extended-sjb-numba-trainer
experiments: V-023, V-067, V-071, E-114, F-034, F-095
added: 2026-12-23, Claude
---

$$
\Psi=e^{J}\,\det[\phi_k(y_i)]_\uparrow\,\det[\phi_k(y_i)]_\downarrow,\qquad
J=\sum_{i<j}u_{s}(r_{ij})+\sum_{m=1}^{4}p_m\sum_{i<j}\sum_{G\in m}\cos G\cdot d_{ij}
$$

$$
u_s(r)=(r-L_c)^3\sum_{l=0}^{8}a_lr^l,\qquad a_1=\frac{3L_c^2a_0-\gamma_s}{L_c^3},\qquad
y_i=r_i+\sum_{j\ne i}\eta_s(r_{ij})\,d_{ij},\qquad \eta_s(r)=(r-L_c)^3\sum_{l=0}^{7}c_lr^l
$$

**Symbols:** $d_{ij}$ minimum image vector in bohr, $L_c=L/2$, $s$ like or unlike spins, $\gamma=1/3,1$ in 2D and $1/4,1/2$ in 3D (like, unlike). $\phi=1,\cos k\cdot y,\sin k\cdot y$ over the closed shell. $u$ and $\eta$ are zero beyond $L_c$. Free numbers: $8+8$ in $u$ ($a_0,a_2,\dots,a_8$ per spin), $8+8$ in $\eta$, 4 in $p$. For fully polarized cells the 16 unlike numbers do nothing.

**Why $a_1$ looks like that:** $u'(0)=3L_c^2a_0-L_c^3a_1$. Setting it to $\gamma$ removes $a_1$ from the fit.

**What is exact and what is not**

| Property | Status |
|---|---|
| slope of $u$ at contact | exact |
| unlike-spin contact slope of $\Psi$ | exact, 1.0000 and 0.5000 in every state we tested where only determinants see moved coordinates |
| like-spin contact slope of $\Psi$ | **wrong** unless $3c_0=L_cc_1$. Backflow adds $2\eta'(0)/(1+2\eta(0))$, see [pair-cusp-with-backflow](pair-cusp-with-backflow.md) |
| smoothness | two continuous derivatives at $L_c$, a jump in the third. Not infinitely smooth, whatever a README says |

**Watch out for:** PR texts say "exact 2D Kato cusp du/dr(0) = 1/3 parallel" (for example [#66](https://github.com/quantum-many-body-leaderboard/open-problems/pull/66), [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74), [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130)). That is true of $u$ and not of the state. The start value of $u$ is a least-squares fit to $-\gamma Fe^{-r/F}$: setting all free numbers to zero gives an attraction that grows with the cell.

**Variants we submit:** cutoff at a fixed length shorter than $L/2$ ([#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124)), the same on fcc cells with rounding in fractional coordinates, valid because the cutoff 6.514 bohr is below half the spacing between cell faces, which is 6.903 bohr at 102 electrons ([#126](https://github.com/quantum-many-body-leaderboard/open-problems/pull/126), [#127](https://github.com/quantum-many-body-leaderboard/open-problems/pull/127), [#128](https://github.com/quantum-many-body-leaderboard/open-problems/pull/128)), and the cutoff stored as a parameter in the size-transferred 2D states.

**In the code:** 2D [state.py](https://github.com/patunz/qmbl-heg2d/blob/7ea9812f993ef36a26f9329a588ad6525f91a86e/state.py#L101-L142), 3D [state3d.py](https://github.com/patunz/qmbl-heg2d/blob/7ea9812f993ef36a26f9329a588ad6525f91a86e/state3d.py#L104-L145), fcc [state.py](https://github.com/jjoshua2/open-problems/blob/b8827a4cdb04a3dfa8a3e2a817143d86f187c6dc/research/heg3d-fcc102b2/submission-fcc102b2/state.py#L56-L95).
