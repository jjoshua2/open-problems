---
title: Oscillator price of the motion, amplitude and their interaction
origin: ours
source: bohm-1953
models: HEG2D
status: derived
checked_how: re-derived from the Gaussian mode energy; an independent implementation reproduced the locked numbers (I = 108.06, 143.68, 201.26 and others), the transport factor h by direct quadrature to 1e-9, and the small-step expansion, by Claude, 2026-12-23
code: collective-oscillator
experiments: E-063, E-070, E-085, F-072, F-074, F-079
added: 2026-12-23, Claude
---

$$
E_{d,a}=\sum_{K_+}\frac{10^6}{N}\left(\frac{q}{r_s}\right)^2\frac{(Z-v)^2}{4Z},\qquad
Z=1+\ell_d\,(v-1-2aF-2b),\qquad \ell_d=\left(1+\frac h8\right)^{-16d}
$$

$$
v=\frac1S=\sqrt{S_0^{-2}+\frac{8r_s}{q^3}},\qquad
h=q^2\sum_{i=1}^6\frac{\pi s_i}{312a_i^2}e^{-q^2/4a_i},\qquad a_i=\frac{4\pi\beta_i}{26}
$$

$$
F=P+Q\,\phi(h),\quad
P=-\frac{10\tau}{3r_sq}\mathrm{erfc}\left(\frac{2\sqrt\tau q}{r_s}\right),\quad
Q=-\frac{r_s^2h^2}{\tau q^2},\quad
\phi(h)=\frac{(\frac12+4h)^2}{1+16h^2}
$$

$$
M=E_{\frac12\frac12}-E_{1\frac12},\qquad A=E_{\frac12\frac12}-E_{\frac12 1},\qquad
I=E_{1\frac12}+E_{\frac12 1}-E_{11}-E_{\frac12\frac12}
$$

**Symbols:** energies in µHa per electron, positive savings. $q=kr_s$. $d$ is the motion fraction (8 steps at $d=1$), $a$ the amplitude fraction, $b$ an extra charge coefficient times $N$. $\tau=18.96989\,(r_s/50)^{3/2}$ bohr squared. $\beta=(.65,1,1.6,2.5,4,6.5)$ and the speeds $s_i$ come from the 26-electron fit in the code. $h$ is the growth per unit time of a density wave under the displacement field.

**Derivation in one line:** a Gaussian state with $1/S=Z$ has mode energy $\frac{k^2}{8}(Z+v^2/Z)$ for each of $\pm\mathbf k$. Subtract the minimum at $Z=v$. The map multiplies each density wave by $(1+h/8)$ at each step, which rescales the quadratic exponent.

The amplitude itself is on [spectral-motion-amplitude](spectral-motion-amplitude.md). In this file $M$ and $A$ use its first row.

**Better closure for $I$:** replace $\phi(h)$ by $\frac14+S\,[\phi(h)-\frac14]$. This was picked on development cells. At $r_s$ below 20 also use the [equal-variance width](equal-variance-smoothing-width.md).

**Holds when:** changes of $M,A,I$ when the charge shells are changed at fixed nodes (E-063, E-070, E-085). Fair for the size of $I$ at $r_s\ge20$.

**Fails for:** the absolute $M$ and $A$. For 45 polarized electrons at $r_s=22$ even the sign of $A$ is wrong (F-074). The version with $\phi=1/4$ fails at $r_s=12$ (F-072). The net $M+A+I$ is a small difference of large terms, so do not trust it.

**In the code:** [collective.py geometry](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/collective.py#L10-L13), [collective.py fields_q](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/collective.py#L15-L22), [collective.py harmonic](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/collective.py#L28-L35), closure in [screening.py predict](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/screening.py#L3-L12).
