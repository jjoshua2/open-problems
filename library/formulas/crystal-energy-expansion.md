---
title: Low density energy of the electron crystal on finite cells: Madelung, zero point, first anharmonic term
origin: ours
source: carr-1961, drummond-2009, loos-2016
models: HEG2D, HEG3D
status: derived
checked_how: second program with its own Ewald sum and automatic derivatives, no tensor formulas shared, reproduces all four coefficients for triangular 9 and 16 and BCC 16 to 8 digits (Claude, 2026-12-23). Literature values differ, see the table
code: coulomb-crystal-phonons
experiments: E-120, V-081, F-122
added: 2026-12-23, Claude
---

$$
\frac EN=\frac{e_M}{r_s}+\frac{\sum_\nu\omega_\nu}{2N\,r_s^{3/2}}+\frac{\eta_4+\eta_3}{r_s^2}+\dots\quad\text{(hartree per electron)}
$$

$$
\eta_4=\frac1{16}\sum_{R\ne0}U^{(4)}(R):(\Gamma_R\otimes\Gamma_R),\qquad
\eta_3=-\frac1{48N}\sum_{abc}\frac{|T_{abc}|^2}{\omega_a\omega_b\omega_c(\omega_a+\omega_b+\omega_c)}
$$

**Symbols:** displacements in units of $r_s$; $\omega$ the square roots of the eigenvalues of the potential Hessian without the translations; $\Gamma_R$ the zero point covariance of a relative displacement times $\sqrt{r_s}$; $U^{(4)}$ the fourth derivative of the periodic pair potential; $T$ the full third derivative in normal coordinates.

| Lattice, coefficient | Ours at N = 1024 | Our size limit | Published |
|---|---|---|---|
| triangular, $r_s^{-3/2}$ | 0.81357 | 0.8137(1) | 0.814 in Drummond and Needs 2009; 0.795 in Loos and Gill 2016, Eq. 55 |
| triangular, $r_s^{-2}$ | +0.04127 | +0.0413 | called unknown in Loos and Gill 2016 |
| BCC, $r_s^{-3/2}$ | 1.32773 | 1.328 to 1.329 | 1.325 (Carr 1961, as quoted there) |
| BCC, $r_s^{-2}$ | -0.35048 | -0.351(1) | -0.365 (Carr and others 1961, as quoted there) |

The size limits are fits in $1/N^p$ with $p$ from 1 to 2 over the last cells. Units: these are hartree. Older papers quote rydberg, twice as large.

**Two warnings about the published numbers.** The 2D value 0.795 is 2 percent below ours and Drummond and Needs, so don't take it from the review. The 3D anharmonic value is 4 percent larger in size than ours, about 1.7 µHa per electron at $r_s=90$. We only have it second hand, and 1961 lattice sums may explain it.

**Holds when:** $r_s$ is large. The electrons are labeled, so exchange is left out. The truncated series is not a variational bound. The free fits of Drummond and Needs give 0.114 and 0.266 for the 2D $r_s^{-2}$ term, but those absorb higher orders. BCC54 at 1.309453 is well below the size limit, so compare a 54-electron state only with the 54-electron value.

**In the code:** [origins/phonons.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/origins/phonons.py#L18-L120), harmonic BCC only [stiffness/crystal.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/stiffness/crystal.py#L37-L66). The crystal displacement that recovers the cubic term is in [origins/trial.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg-periodic-fields/origins/trial.py).
