---
title: Turn a balanced trial into a polarized one (half contrast rule)
origin: ours
source: 
models: HEG2D
status: checked
checked_how: zero contact slope and the 0.75, 0.25, -0.5 mixture re-derived and matched to two code paths, by Claude, 2026-12-23. The factor one half is a fit at 37 electrons
code: size-transfer-generator, cusp-carrier-density-transfer
experiments: E-058, F-065, V-057, E-059, E-055
added: 2026-12-23, Claude
---

$$
\eta'=\frac{\eta_\parallel+\eta_{\rm anti}}2,\qquad
u'_\parallel=u_\parallel+f\left[\frac{u_{\rm anti}-u_\parallel}2-C_{1/3}\right],\qquad f=\frac12
$$

$$
C_\gamma(R)=-\gamma H\int_{\min(1,R/H)}^1(1-x)^2\left(1-12x+45x^2-66x^3+33x^4\right)^2dx
$$

**Symbols:** $u$ is the pair function in $\log\Psi$ with contact slopes $1/3$ (parallel) and $1$ (opposite), per bohr. $\eta$ is the backflow function. $H$ is the radial cutoff in bohr. $C_\gamma$ is a compact function with slope $\gamma$ at $R=0$ and value $-\gamma H/30$ there. Subtract the first eight shells of the change from $Np$, so that only the short range moves.

**Why the bracket is safe:** its slope is $(1-1/3)/2-1/3=0$, so the parallel cusp stays. With $f=1/2$ the result is $\frac34u_\parallel+\frac14u_{\rm anti}-\frac12C_{1/3}$.

**Fitted on:** one scan of $f$ at 37 polarized electrons, $r_s$ 30 and 40, from the 26-electron balanced state. No derivation of $f$ exists. The full step $f=1$ failed the overlap gate at $r_s$ 30 and 40.

**Failed at:** 37 electrons at $r_s=40$, where the transferred state stays about 59 µHa per electron above a separately fitted one (V-057). A source that is already polarized is better where one exists (E-059).

**The same carrier $C$** is used to change the density of a Jastrow, see [jastrow-density-transfer](jastrow-density-transfer.md).

**In the code:** [tail.py spin_models](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/tail.py#L7-L23), [half_spin.py transfer_half](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/half_spin.py#L9-L15), [star13.py shape](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star13.py#L35-L53); carrier in [kernel35.py polynomial](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/kernel35.py#L8-L21).
