---
title: RPA charge Jastrow and structure factor of the 2D gas in q = k r_s
origin: paper
source: kwon-1993, holzmann-2003, gori-giorgi-2004, gaudoin-2001
models: HEG2D
status: checked
checked_how: same as Holzmann 2003 Eq. 59 with S0 = 1 and the 2D potential, same small-q limit as Gori-Giorgi 2004 Eq. 8, and equal to the stored code values, by Claude, 2026-12-23; Kwon 1993 Eq. 5 could not be opened
code: collective-oscillator, finite-shell-start
experiments: F-066, F-076, F-085, V-057
carries_to: HEG3D, Hubbard
carry_tried: no
added: 2026-12-23, Claude
---

$$
\log\Psi\ni\sum_{\mathbf k\in K_+}T_k\left(|\rho_{\mathbf k}|^2-N\right),\qquad
T_k=\frac{1}{2N}\left[\frac1{S_0(k)}-\sqrt{\frac1{S_0(k)^2}+\frac{8r_s}{q^3}}\right]
$$

$$
S_{\rm RPA}=\left[S_0^{-2}+\frac{8r_s}{q^3}\right]^{-1/2}\ \longrightarrow\ \frac{q^{3/2}}{\sqrt{8r_s}}\quad(q\to0)
$$

**Symbols:** $\log|\Psi|$ (not its square). $\rho_{\mathbf k}=\sum_je^{i\mathbf k\cdot\mathbf r_j}$. $K_+$ holds one vector of each $\pm\mathbf k$ pair. $q=kr_s$. Hartree units. $S_0$ is the [ideal structure factor](ideal-shell-structure-factor.md).

**Where $8r_s/q^3$ comes from:** $4nv_k/k^2$ with $v_k=2\pi/k$ and $n=1/(\pi r_s^2)$, both in hartree and bohr. The plasma frequency is $\omega_k=\sqrt{2\pi nk}=\sqrt{2k}/r_s$, and the limit above is $k^2/2\omega_k$.

**Holds when:** long waves. It misses the cusp conditions at contact and any backflow. The leading term does not depend on spin polarization.

**Watch out for:**
- Holzmann 2003 writes $2nu_q=-1+\sqrt{1+2nv_q/\varepsilon_q}$ with $\Psi\propto e^{-U}$, so the sign is opposite, and with $S_0=1$.
- Gori-Giorgi 2004 uses $q=k/k_F$ with $k_F$ of the unpolarized gas. Our $q$ is $\sqrt2$ times theirs. Their Eq. 8, $q^{3/2}/(2^{3/4}r_s^{1/2})$, is then the same limit.
- In 3D the term is $12r_s/q^4$, not $8r_s/q^3$.
- For a sum over all $\pm\mathbf k$, use half of $T_k$.
- In a two-spin gas the matrix form $V=[O^{-2}+(8r_s/q^3)ee^T]^{1/2}$, $O=\mathrm{diag}(S_{0\sigma})$, $e_\sigma=\sqrt{N_\sigma/N}$ reduces to this one when the spins are balanced. It priced our spin tests badly (F-076).
- As a full Jastrow without a fitted short range it failed the overlap gate (F-066).

**In the code:** [size_rule.py rpa_charge](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/size_rule.py#L41-L44) returns $NT_k$; [first_edge.py raw](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/first_edge.py#L6-L25) returns $T_k$; the two-spin form is in [spin_matrix.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/spin_matrix.py).

**Other problems** (our inference, not tested): in 3D use the 3D Coulomb transform. On Hubbard use U and the lattice bubble, valid at weak coupling only.
