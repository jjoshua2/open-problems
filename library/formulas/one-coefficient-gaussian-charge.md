---
title: One-number Gaussian charge correction fitted on 13 electrons
origin: ours
source: 
models: HEG2D
status: derived
checked_how: coefficient .3195446656 recomputed from the stored derivative and metric; identity with a charge-shell shift checked by algebra, by Claude, 2026-12-23
code: periodic-cell26-geometry
experiments: V-064, E-078, F-082, F-083, F-084, V-066
added: 2026-12-23, Claude
---

$$
\Delta\log\Psi=-\frac aN\sum_{K_+}W(y)\,e^{-q^2/4}\left(|\rho_{\mathbf k}|^2-N\right),\qquad
a=0.3195446656\left(\frac{r_s}{30}\right)^{3/2}
$$

$$
W(y)=1-\max(0,2y-1)^2,\quad y=\frac{q^2}{q_{\max}^2}<1,\qquad q_{\max}^2=\frac{4\pi\,(14.5)}{26}
$$

**Symbols:** $q=kr_s$, one vector per $\pm\mathbf k$ pair, zero outside $q_{\max}$. $W$ was added later and is optional ($W=1$ in the first version).

**Fitted on:** one cell, 13 polarized electrons on the triangle at $r_s=30$: $a=-g^Td/(2g^THg)$ with $g=-e^{-q^2/4}$, $d$ the energy slope of the charge shells and $H$ the kinetic metric. The power $3/2$ and the Gaussian shape were chosen after seeing more cells. $\sqrt{r_s}$ scaling did about as well at 13 electrons, $r_s=42$.

**Worked on:** polarized states built by [size transfer](charge-transfer-across-size.md) and not refitted: 13, 19, 21 and 31 electrons, $r_s$ 22 to 42, both cell shapes (V-064, E-078).

**Failed on:** the balanced neural 26-electron states at every density from 16 to 50 (F-082).

**Why it can fail:** it is exactly a shift of the charge shells the state already has,

$$
\Delta c_k=-\frac aN\,W(y)\,e^{-q^2/4}
$$

so an optimized state gains nothing from it. Check for this identity before adding any smooth function of $|\rho_{\mathbf k}|^2$ to a fitted state.

**In the code:** [star_gauss.py train](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_gauss.py#L5-L14), [star_gauss.py strengths](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_gauss.py#L15-L17), taper in [residual_edge.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/residual_edge.py).
