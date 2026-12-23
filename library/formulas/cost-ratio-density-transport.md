---
title: Carry the motion and amplitude costs to a new density from one sample
origin: ours
source: 
models: HEG2D
status: derived
checked_how: first-order formula re-derived; stored path errors (5.25, 4.23, 3.06 near and 31.25, 16.07, 11.53 far) read back from the data file, by Claude, 2026-12-23
code: collective-oscillator, density-reweighting-star
experiments: E-060, V-061, E-087, E-169, F-077, F-079
added: 2026-12-23, Claude
---

$$
\hat C(r)=\frac{I_*(r)}{I_0}\left[C_0+\log\frac r{r_0}\ \Pi\left(\dot C_0-\frac{\dot I_0}{I_0}C_0\right)\right],\qquad C=(M,A,I)
$$

$$
\Pi=1\ \text{(full)},\qquad \Pi=\tfrac12\,hh^T,\ h=(1,-1,0)\ \text{(projected)},\qquad
\dot E=\langle\dot e\rangle+\mathrm{Cov}(e,\dot l)
$$

**Symbols:** $C_0$ and $\dot C_0=dC/d\log r_s$ measured on one ensemble at $r_0$, at fixed size and spin. $e$ is the energy integrand and $l$ the log weight of a reweighted corner, so $\dot l$ is twice the change of $\log|\Psi|$. $I_*(r)$ is any good predictor of the interaction, here the oscillator with the [equal-variance width](equal-variance-smoothing-width.md). $\Pi$ projected keeps only the part where $M$ and $A$ move in opposite directions.

**Why divide by $I$:** the ratios $M/I$ and $A/I$ change slowly and may cross zero, while $I$ carries most of the density dependence. The first-order step is exact in slope at $r_0$ and keeps $G=M+A+I$.

**Tested on:** 25+1 electrons from $r_s$ 22 to 14 (full slope, frozen before sampling, V-061), 29 electrons from 30 to 20 and 40 (E-060), 45 polarized from 22 to 35 (projected, frozen, E-087), 13 polarized from 30 to 14, 22 and 42 (E-169). For steps below a factor 1.6 in $r_s$ the mean error is a few µHa per electron.

**Fails for:** big steps (error about 30 on $M$ from 25 to 8), and the common part of $M$ and $A$, which the projected version cannot see. Fixed ratios by spin alone failed (F-077).

**In the code:** [charge_response.py transport](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/charge_response.py#L29-L39), slopes in [corner_change.py](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/corner_change.py), audit in [spin_path.py audit](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/spin_path.py#L5-L40).
