---
title: Structure factor S0(k) of filled shells in a finite 2D cell
origin: standard
source: 
models: HEG2D
status: checked
checked_how: overlap count reproduced a Monte Carlo average over a 13-electron determinant for 8 shells within 2 SE, and the infinite-gas limit within 0.009 at 634 electrons, by Claude, 2026-12-23
code: collective-oscillator
experiments: E-063, E-069
added: 2026-12-23, Claude
---

$$
S_0(\mathbf k)=1-\frac1N\sum_{\sigma}\#\{\mathbf p:\ \mathbf p\in\mathrm{occ}_\sigma,\ \mathbf p+\mathbf k\in\mathrm{occ}_\sigma\}
$$

$$
S_0(q)\to\frac2\pi\left[\arcsin y+y\sqrt{1-y^2}\right],\qquad y=\frac{q}{2k_Fr_s}\le1,\qquad S_0=1\ \text{for}\ y>1
$$

**Symbols:** $\mathrm{occ}_\sigma$ is the set of occupied plane waves of spin $\sigma$ (integer vectors at Gamma). $N$ counts both spins. $q=kr_s$ is dimensionless. $k_Fr_s=\sqrt2$ for the unpolarized gas and $2$ for the polarized one. In a square cell with $L=r_s\sqrt{\pi N}$ the squared shell index $m$ gives $q=\sqrt{4\pi m/N}$, so $r_s$ drops out.

**Holds when:** the first line is exact for one Slater determinant of plane waves with no backflow or Jastrow. The second line is the infinite gas with equal spins or one spin. For mixed populations sum over spins with weights $N_\sigma/N$, each with its own $k_{F\sigma}$.

**Watch out for:** the finite sum matters at the sizes we run. At 634 electrons the smallest shell is still 0.0662 against 0.0633 in the limit. Particle numbers that do not fill a shell need another definition: the code stops there on purpose.

**In the code:** [gradient_rule.py modes](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/gradient_rule.py#L8-L21) (all half-plane modes up to a cut), [size_rule.py ideal](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/size_rule.py#L31-L40) (first eight shells), [star13.py modes](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star13.py#L16-L29) (square or triangular cell).
