---
title: Neutral Gaussian long-wave correction with a wavelength profile
origin: ours
source: 
models: HEG2D
status: derived
checked_how: transforms, zero-integral and zero-curvature conditions and the real-space kernel verified by quadrature to 1e-14, JAX code read against the formula, by Claude, 2026-12-23
code: gaussian-profile-state, particle-mesh-flow
experiments: V-059, E-067, E-071, E-086, F-069, F-071, F-082
added: 2026-12-23, Claude
---

$$
\Delta\log\Psi=\frac1N\sum_{K_+}H_q\,f(x)\left(|\rho_{\mathbf k}|^2-N\right),\qquad
H_q=-\frac{2p\tau}{r_sq}\,\mathrm{erfc}\left(\frac{2\sqrt\tau q}{r_s}\right)e^{-x},\qquad x=\frac{q^2}4
$$

$$
f=x\ \ \text{(balanced source, polarized target)},\qquad f=x\left(1-\frac x3\right)\ \ \text{(same spin state)},\qquad f=\frac13\ \ \text{(older version)}
$$

**Symbols:** $q=kr_s$, $p=1+r_s/20$, $\tau=18.96989\,(r_s/50)^{3/2}$. Applied to the input coordinates of the eight-step map, on top of the core softened with $s=p\tau$ in place of $\tau$. One vector per $\pm\mathbf k$ pair.

**What is derived:** $\frac{2\pi}{k}\mathrm{erfc}(2\sqrt\tau k)$ is the 2D transform of $\mathrm{erf}(r/4\sqrt\tau)/r$. In units of $r_s$ the transforms of $xe^{-x}$ and $x^2e^{-x}$ are $(1-y)G$ and $(2-4y+y^2)G$ with $G=e^{-y}/\pi$, $y=(r/r_s)^2$. Both integrate to zero, so the leading charge response at small $q$ stays. In the family $x-\beta x^2$ only $\beta=1/3$ has no curvature of the source at contact.

**What is not derived:** the unit strength, the choice between the two shapes by spin, and the factor $1/3$ of the older version. All were picked on 26, 29, 37 and 42 electron cells at $r_s$ 12 to 40.

**Real-space pair kernel** (free space, for a check or a cutoff scheme), $\delta=0$ or $1$ for the two shapes:

$$
-\frac{2p\tau}{r_s\sqrt\pi}\int_{\arctan2c}^{\pi/2}e^{-by}\left[bL_1(by)-\frac{2\delta}3b^2L_2(by)\right]d\theta,\qquad b=\cos^2\theta,\quad c=\frac{2\sqrt\tau}{r_s}
$$

$L_n$ are Laguerre polynomials.

**Holds when:** the transferred charge shells use the [single compensation](charge-transfer-across-size.md). With the doubled one the older filter costs energy (F-069). Resolved gains are on polarized targets built from a balanced source. The 50-electron balanced gain is not resolved. On the neural 26-electron states, whose shells were already optimized, a similar Gaussian only costs (F-082).

**In the code:** [wave_state.py builder](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_state.py#L17-L36), [wave_mesh.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_mesh.py); tests in [gradient_rule.py project](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/gradient_rule.py#L23-L34).
