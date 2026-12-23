---
title: Carrying a fitted Jastrow to another density with the cusp kept
origin: ours
source: gori-giorgi-2004
models: HEG2D
status: derived
checked_how: Claude, 2026-12-23: composition law and the minimal polynomial re-derived; orthogonality, height 1/30 and integral 1/840 confirmed in exact fractions, and the general formula rerun for dimensions 1 to 3 and degrees 0 to 10. Compared with kernel35.py lines 8 to 45.
code: cusp-carrier-density-transfer
experiments: E-055, E-056, F-064, E-165, E-017
added: 2026-12-23, Claude
---

$$
U'=\sqrt t\,(U-C)+t\,C,\qquad t=r_s'/r_s,
$$

$$
C=\sum_{i<j}\gamma_{ij}\,c(R_{ij}),\quad c(R)=-H\int_{R/H}^{1}(1-s)^2p_4(s)^2\,ds,\quad p_4=1-12s+45s^2-66s^3+33s^4 .
$$

**Symbols:** $U$ the log-Jastrow of the source at the same fractional positions, $R$ minimum-image distance in bohr in the source box, $H=L/2$, $c=0$ beyond $H$. $\gamma=1$ for unlike and $1/3$ for like spins, see [cusps](pair-cusp-with-backflow.md). The fractional backflow determinant is left alone.

**Why two scalings:** long waves want $\sqrt t$ (see [the scaling](effective-time-density-scaling.md)), but the contact slope in bohr is fixed, so in fractional units it must grow as $t$. $C$ carries only the contact slope.

**Why this $C$:** among slopes $(1-s)^2f(s)$ with $f\ge0$, $f(0)=1$ and degree at most 8, it has the smallest area-weighted integral. In $d$ dimensions with $f=p_m^2$,

$$
p_m(s)=\frac{P_m^{(d,2)}(1-2s)}{\binom{m+d}{m}},\qquad
\int_0^1s^{d-1}(1-s)^2p_m^2\,ds=\frac{B(d,m+3)}{\binom{m+d}{m}} .
$$

For $d=2$, $m=4$ this is $1/840$, against $1/132$ for the slope $(1-s)^{10}$ that we tried as a broad control. $c(0)=-H/30$.

**Holds when:** same $N$ and spin. Applying it twice equals applying it once with the product of the factors, also backwards. Tested from an anchor at $r_s=15$ to between 23 and 35. The anchor itself comes from fits at 10 and 20. The minimal integral is a geometric choice, not an energy bound.

**In the code:** [polynomial and coefficients](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/kernel35.py#L8-L45), [general dimension and degree](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-tangent/degree.py#L10-L31).
