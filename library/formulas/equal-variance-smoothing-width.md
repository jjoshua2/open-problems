---
title: Equal-variance smoothing width for the oscillator price
origin: ours
source: 
models: HEG2D
status: derived
checked_how: width slope re-derived, 201.26 and exponent 1.271 at 29 electrons r_s 8 reproduced by an independent code, table of mean errors recomputed from the archive, by Claude, 2026-12-23
code: collective-oscillator
experiments: E-068, E-061
added: 2026-12-23, Claude
---

$$
c_{\rm eff}^2=\frac12\left[c(r_s)^2+c(20)^2\right],\qquad c(r)=\frac{2\sqrt{\tau(r)}}{r},\qquad
\frac{d\log c_{\rm eff}}{d\log r_s}=-\frac{1}{4\left(1+\sqrt{r_s/20}\right)}
$$

**Symbols:** $c$ is the width in $\mathrm{erfc}(cq)$, with $q=kr_s$ and $\tau=18.96989\,(r_s/50)^{3/2}$, so $c\propto r_s^{-1/4}$. Only $P$ of the [oscillator price](collective-oscillator-costs.md) uses $c_{\rm eff}$. The wavefunction and all other factors stay as they were. Use it with the $S$-weighted closure for $\phi(h)$.

**Idea behind it:** two independent Gaussian smearings add their variances, one fixed in units of the spacing and one following the trial's diffusion time. The equal split and the anchor 20 are choices.

**Fitted on:** 37 archived values of the interaction $I$ at $r_s$ 10 to 40, with repeated cells. Mean error there 1.12 against 1.84 for the original width and 1.30 for the [power law](motion-amplitude-interaction-law.md). It is worse than the original width at $r_s$ 30 to 40 (0.87 against 0.45).

**Test on unseen data:** 29 electrons at $r_s=8$: value passed, density slope missed its tolerance (E-068). The power law passed the value too, so this does not separate the two.

**In the code:** [wave_width.py price](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/wave_width.py#L10-L23) with `anchor="quadrature"`; also [star_law.py theory](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_law.py#L6-L14).
