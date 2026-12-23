---
title: Reweight one sample to another density with a zero-integral kinetic correction
origin: ours
source: 
models: HEG2D
status: derived
checked_how: divergence identity re-derived; for the unmoved state it turns the mixed estimator into the new local energy exactly, by Claude, 2026-12-23. Forward and rebuilt energies in the notes agree to 1.2e-10
code: density-reweighting-star
experiments: E-169
added: 2026-12-23, Claude
---

$$
D=(\sqrt t-1)U+(t-\sqrt t)C,\quad t=\frac{r_{\rm new}}{r_{\rm old}},\qquad p\propto|\Psi_0|^2e^{2(D+F)}\det J
$$

$$
e\ \to\ e-\frac{10^6}{2NL^2}\left[\Delta D+2v\cdot(u+v+\nabla F)+v\cdot\nabla\log\det J\right],\qquad v=\nabla D
$$

**Symbols:** positions in units of the new box side $L=r_{\rm new}\sqrt{\pi N}$, so nodes and map stay fixed. $U$ is the whole input Jastrow, $C$ the compact cusp carrier of [the density step](jastrow-density-transfer.md). $u=\nabla\log|\Psi_0|$ at the old density, $F$ the outer amplitude at the new one, $J$ the Jacobian of the coordinate map. $e$ in µHa per electron from the mixed kinetic estimator. Weights do not change.

**Why it is free:** the bracket is $\nabla\cdot(pv)/p$, and the integral of a divergence over the torus is zero. $|\Psi_0|^2$ vanishes at the nodes, so they add nothing.

**What it does:** the plain mixed estimator still leans on the old state's local kinetic energy, which is noisy after a density change. With no map and no outer amplitude ($J=1$, $F=0$) the corrected integrand is exactly the local energy of the rescaled state.

**Use:** scale the stored kinetic and potential terms by $t^{-2}$ and $t^{-1}$ first. Accumulate $v\cdot\nabla\log\det J$ by carrying the one direction $v$ through the map.

**Holds when:** both states share their nodes. A change of determinant or of backflow needs a new derivation.

**Limits:** it removes noise from the kinetic term only. From $r_s$ 30 to 14 the mean error on $M$ and $A$ was still 16 µHa per electron with a weight fraction above .66 (E-169). The 14 case was looked at after the fact.

**In the code:** [star_stein.py batch](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_stein.py#L4-L34), [star_density.py bridge](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_density.py#L6-L39).
