---
title: Carry a fitted charge Jastrow to another particle number
origin: ours
source: kwon-1993, holzmann-2016, chiesa-2006
models: HEG2D
status: mismatch
checked_how: normalization re-derived and tested; size_rule.py candidates() and so portable.generate() use a = 2 (the doubled version) where the exact identity needs a = 1. Confirmed by running the code: residual 2e-15 at a = 2 and 2.06 at a = 1 for 21 to 37 electrons, by Claude, 2026-12-23. The notes know this and correct it later
code: size-transfer-generator
experiments: V-057, V-058, F-066, F-069, F-070, E-059, E-062
added: 2026-12-23, Claude
---

$$
N_tp_t(q)=D_q\left[N_sp_s\right]+a\left(D_q[B_s]-B_t(q)\right),\qquad a=1
$$

$$
B(q)=2\int_0^{H/r_s}z\,u_c(r_sz)\,J_0(qz)\,dz,\qquad
D_q[v]=R_t(q)\ \mathrm{interp}_{q_s\to q_t}\left(\frac{v}{R_s}\right),\qquad R=NT_k
$$

**Symbols:** $s$ is the source gas, $t$ the target at the same $r_s$. $p$ is the checkpoint's shell coefficient: the state holds $\frac12\sum_{\mathbf G}p_G(|\rho_G|^2-N)$ over both signs, the same as $\sum_{K_+}p_G(|\rho_G|^2-N)$. $u_c$ is the pair function in $\log\Psi=\sum_{i\lt j}u$, averaged over the two spin channels, kept in bohr with its cutoff $H=L_s/2$. $B$ is $N$ times its Fourier coefficient. $R$ is $N$ times the [RPA coefficient](rpa-charge-jastrow-2d.md). The ratio is linear in $q$ and constant below the lowest source shell.

**Why $a=1$:** a pair sum equals $\sum_{K_+}\hat u_k(|\rho_k|^2-N)$ plus a constant, so the total charge coefficient is $B+Np$. Interpolating that total gives $a=1$.

**In the code (this is the trap):**
- [size_rule.py candidates](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/size_rule.py#L46-L61) has $a=2$. [portable.py generate](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/portable.py#L8-L20) inherits it.
- Corrected states take the midpoint of the $a=2$ and $a=0$ coefficients: [convention.py case](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/convention.py#L9-L42), [action_state.py generate](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/action_state.py#L14-L36), [predict25.py trial](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/predict25.py#L12-L22).
- [star13.py shape](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star13.py#L35-L53) has $a=1$ from the start.

**How much it matters:** little for the energy of the plain state at 37 and 42 electrons, and once the wrong way round (V-058). It decides the sign of what the later long-wave correction does (F-069, F-070). Use $a=1$ for anything built on top.

**Holds when:** same density and same spin state in source and target, closed shells, target not smaller than the source (for 18 electrons the notes project the radial part onto a shorter cutoff). Eight shells only, so the uncovered band grows with $N$. Tested from 21 and 26 to 18 up to 58 electrons at $r_s=30$, then at other densities.
