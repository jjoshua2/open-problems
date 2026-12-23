---
title: Zero total momentum: projected crystal energy and the size of the gain
origin: ours
source:
models: HEG2D, HEG3D
status: derived
checked_how: projected energy identity against an explicit projection of a two-particle determinant on a ring, and the Gaussian formula on a two-particle toy to 11 digits; tested numerically by Claude, 2026-12-23; predicted 6.012 and 13.462 reproduced from the stored crystal parameters
code: translation-projection
experiments: E-119, E-010, E-008, E-170, V-013, V-077, E-012
carries_to: Hubbard, tJ, J1J2
carry_tried: no
added: 2026-12-23, Claude
---

$$
E_P=\frac{\int dX\,d\delta\;\psi_-\psi_+\,\tfrac12\left(E_L^-+E_L^+\right)}{\int dX\,d\delta\;\psi_-\psi_+},\qquad\psi_\pm=\psi(X\pm\delta/2)
$$

$$
\frac{E_{pin}-E_{P=0}}{N}\approx\frac{d\,a}{4N r_s^2}\ \text{hartree}
$$

**Symbols:** $\delta$ is a common shift of all electrons, uniform over one cell of the lattice translations that leave the state unchanged, signs included. $a$ is the localization precision in $\exp(-a|x-R|^2/2)$ with $x$ in units of $r_s$.

**Estimator used.** Shifts are drawn from a wrapped Gaussian of variance $2/(Na)$ plus 3 percent uniform. A pinned sample is used as midpoint or endpoint so that the sampled density is $0.92\psi_0^2+0.04\psi_-^2+0.04\psi_+^2$. The weight is $\psi_-\psi_+$ over that density and the shift density. Keep the sign.

**Holds when:** the second formula assumes unwrapped Gaussians, where the center of mass factors out exactly. It matched the measured gains to a few percent at 54, 64 and 128 electrons (E-119). For $a\propto\sqrt{r_s}$ the gain falls as $1/(N r_s^{3/2})$. Apply any later correction to the projected energy itself. Pinned gains overstate it, since better orbitals also lower the projection gain. Use the primitive cell of the state, not the conventional one, or most samples land on a second peak (E-170).

**In the code:** [lattice/translate.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/lattice/translate.py#L11-L53) and, for twisted 64 and 128 electron cells, [competition/momentum.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/competition/momentum.py#L4-L56).

**Other problems** (our inference, not tested): replace the integral over shifts by a finite sum over lattice translations.
