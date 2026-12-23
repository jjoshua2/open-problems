---
title: Sum of pairing determinants and like-spin Pfaffians with residual weights
origin: ours
source:
models: HEG2D
status: checked
checked_how: Claude, 2026-12-23: PR 42 text compared with state_s_magp_pf.py line by line, channel sum agrees. Pfaffian sign factor tested on a random block matrix; exchange sign and unlike-spin slope of the packaged state tested
code: pairing-and-flow-state-2d
experiments: V-070, E-096
carries_to: Hubbard, tJ, HEG3D
carry_tried: no
added: 2026-12-23, Claude
---

$$
S=d_0+w_1\det G_1+w_2(\det G_2-d_0)+w_3\det G_3+w_4(\det G_4-d_0)+\sum_{a=1,2}v_a\left(\epsilon P_a-d_0\right)
$$

$$
P_a=\frac12\sum_{\mu=x,y}\mathrm{Pf}\begin{pmatrix}F^\mu_{\uparrow\uparrow}&G_0\\-G_0^T&F^\mu_{\downarrow\downarrow}\end{pmatrix},\qquad
F^\mu(q)=A_a\sin\frac{2\pi q_\mu}L\,e^{-r_{per}^2(q)/2\omega_a^2},\qquad \epsilon=(-1)^{n(n-1)/2}
$$

**Symbols:** $d_0=\det G_0$ the base pairing determinant, $n=N_\uparrow=N_\downarrow$, $\omega=0.8\,r_s$ and $1.5\,r_s$. $G_1$ adds shell cosines, $G_2$ three Gaussians, $G_3$ uses stretched backflow and only occupied shells, $G_4$ a Gaussian scaled by the surroundings of each electron. Everything is divided by a common scale so that $d_0=\pm1$ inside the code.

**Why residuals:** $w(\det G-d_0)$ keeps the reference weight at one while a channel is still equal to $d_0$, so it does not have to compete with itself. Channels 1 and 3 are added in full.

**Sign factor:** with $F=0$ the Pfaffian equals $\epsilon\det G_0$. For $n=13$, $\epsilon=+1$.

**Watch out for:** the fitted weights are large and cancel ($w_1=4.7$, $w_2=-4.0$, $v_1=15.2$), so quote the whole sum and not one channel. $\log|S|$ goes to minus infinity on a node that no single determinant has.

**Also in the packaged state but not in the PR title:** a small message-passing network in the Jastrow, the backflow and the pairing function, eight charge and eight spin wave displacements, spin structure factor and ten density triangles. All have non-zero coefficients (447 numbers stored, 2 unused).

**In the code:** [state_s_magp_pf.py](https://github.com/jjoshua2/open-problems/blob/851419b14217eaee5c73ff9491fcd2403f9fc664/qmbl-heg2d-ode-combined/state_s_magp_pf.py#L143-L221), base [base_agp.py](https://github.com/jjoshua2/open-problems/blob/851419b14217eaee5c73ff9491fcd2403f9fc664/qmbl-heg2d-ode-combined/base_agp.py#L180-L320).

**Other problems** (our inference, not tested): use a stripe determinant as the main channel and d-wave pairs as the small one.
