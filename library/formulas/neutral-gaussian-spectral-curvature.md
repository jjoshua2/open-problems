---
title: Neutral Gaussian spectral kernel curvature a=2/(d+4) and its identifiability
origin: ours
source:
models: HEG3D, HEG2D
status: derived
checked_how: zero-curvature algebra verified; Gram/linear-response identifiability computed own code, MC uniform and S(q)-weighted robustness, by Muse, 2026-12-23 (O-34)
code:
experiments: O-34, V-087
carries_to: Hubbard
carry_tried: no
added: 2026-12-23, Muse
---

$$
f_d(x)=x(1-a x),\qquad x=q^2/4,\qquad a=\frac{2}{d+4}\ \ (2/7\ \text{in 3D},\ 1/3\ \text{in 2D})
$$

**Symbols:** $q=kr_s$ dimensionless wavevector, $d$ dimension. Kernel enters
$\sum_q c_q f_d(q^2/4)(|\rho_q|^2-N)$ with inherited erfc filter $c_q$;
zero mode omitted.

**Derived:** real-space source $S(y)$, $y=(r/r_s)^2$, $h=d/2$:
$S'(0)/G=-(h+1)+a(h+1)(h+2)$, so zero contact curvature iff
$a=1/(h+2)=2/(d+4)$. This constrains the source before Coulomb smoothing;
it is not a measured energy optimum.

**Identifiability (O-34, research only):** $F(a)=A-aB$ (z and z^2 shell
components), $\rho(A,B)\approx0.90$ at 14e rs30-90. Linear response with
V-087 fitted gains: at rs90, $a=0$ loses $\approx1.2$ µHa/e vs $a=2/7$,
$a\in[0.11,0.41]$ within 0.58 µHa/e of optimum, $\sigma_a\sim0.2$.
Energy gains alone do not isolate 2/7; keep it as derived prior.

**In the code:** [curvature.py](https://github.com/jjoshua2/open-problems/blob/88edcd658d8464bc805e6ee0864624fdce3a9d92/research/o34-spectral-curvature/curvature.py), source formula in heg-periodic-fields README at 98e6197.

**Other problems** (our inference, not tested): lattice density-wave kernels
could use the same zero-curvature source constraint; discrete Brillouin-zone
shells change the Gram and identifiability.
