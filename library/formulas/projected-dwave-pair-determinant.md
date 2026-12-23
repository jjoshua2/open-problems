---
title: Projected d-wave pairing determinant with antiferromagnetic and stripe channels
origin: standard
source: sorella-2002
models: tJ
status: checked
checked_how: Claude 2026-12-23: pairing function compared with the text after Eq. 2 of Sorella 2002, local energy of the code compared with brute-force neighbours on 8x8 (1e-13)
code: tj-agp-vmc, tj-krylov-basis-state
experiments: V-103
added: 2026-12-23, Claude
---

$$
\psi(x)=\det\left[F_{r_\alpha,r'_\beta}\right]e^{J},\qquad F_{ij}=f(r_i-r_j)+\eta_i f_{AF}(r_i-r_j)+\zeta_i f_{str}(r_i-r_j)
$$

$$
f_{\mathbf k}=\frac{\Delta_{\mathbf k}}{\xi_{\mathbf k}+\sqrt{\xi_{\mathbf k}^2+\Delta_{\mathbf k}^2}},\quad
\xi_{\mathbf k}=-2(\cos k_x+\cos k_y)-\mu,\quad \Delta_{\mathbf k}=\Delta(\cos k_x-\cos k_y)
$$

**Symbols:** rows are the up electrons, columns the down electrons, $N_\uparrow=N_\downarrow$. $\eta_i=(-1)^{x+y}$, $\zeta_i=\eta_i\cos[2\pi(x+\tfrac12)/8]$. The projection onto no double occupancy is done by the sampler, which never leaves that space. Hole and spin Jastrow factors use $h_i$ and $m_i=n_\uparrow-n_\downarrow$ with a sum over ordered pairs and a factor 1/2.

**Watch out for:** on the diagonal $k_x=\pm k_y$ the gap is zero and $f_{\mathbf k}$ is 0/0 or infinite inside the Fermi sea. Our code puts 10 there when $\xi<0$. It is only a starting point: all 64 values of each channel are then optimised freely. The antiferromagnetic and stripe channels break translation and spin symmetry, unlike the state in the paper.

**In the code:** [starting values](https://github.com/jjoshua2/open-problems/blob/509e2ba6f8de729100dad58f12b4cf7055c1ef42/qmbl-other-families/vmc_tj_stripe.py#L36-L54), [amplitude](https://github.com/jjoshua2/open-problems/blob/509e2ba6f8de729100dad58f12b4cf7055c1ef42/qmbl-other-families/vmc_tj_stripe.py#L56-L127).
