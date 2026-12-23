---
title: Empirical law for the motion-amplitude interaction energy
origin: ours
source: 
models: HEG2D
status: checked
checked_how: power law recomputed against the stored values: chi-square 36.9 for 12 polarized cells, so the fixed prefactor is rejected at the size of the error bars although every miss is under 6 percent; slopes and the oscillator exponent recomputed too, by Claude, 2026-12-23
code: collective-oscillator
experiments: V-106, E-061, E-068, E-084, F-072, F-079, F-100
added: 2026-12-23, Claude
---

$$
I\simeq150\left(\frac{10}{r_s}\right)^{4/3}\ \text{µHa per electron}
$$

$$
\alpha(r_s)=-\frac{d\log I_{\rm osc}}{d\log r_s}:\quad 1.175\ (12),\quad 1.295\ (25),\quad 1.323\ (30),\quad 1.366\ (40)
$$

**Symbols:** $I=E_{84}+E_{48}-E_{44}-E_{88}$: first index 4 or 8 motion steps, second index the amplitude in eighths. It is the extra saving when both are doubled, not the net gain. The second line is the continuum [oscillator](collective-oscillator-costs.md) with $\phi=\frac14$, $r_s$ in brackets.

**Fitted on:** plain Slater-Jastrow-backflow states of 21 to 42 electrons, $r_s$ 5 to 40 (V-106), all with the same six Gaussian speeds. It is a property of this trial family. It is not a law of the electron gas.

**How good it is:** within 3 µHa per electron for almost every cell tried, 9 to 58 electrons, $r_s$ 8 to 50, both cell shapes, all spins. The error bars are smaller than that. Over 12 polarized cells a free prefactor and exponent give $1.299\pm.017$. With one prefactor per cell the exponent is $1.313\pm.018$. For balanced 26 electrons on the triangle it is $1.361\pm.017$.

**Watch out for:**
- $4/3$ is not derived. The oscillator exponent drifts through $4/3$ as the density changes, and most of the slope comes from the $\sqrt{r_s}$ scaling of the starting Jastrow.
- It predicts the interaction only. The separate costs $M$ and $A$ change sign and size with spin and shell, so it cannot tell whether a longer map pays (F-079).
- **It fails at high density.** At 42 electrons and $r_s=1$ it gives 3232 against 2495 ± 145 and 2756 ± 187 measured. The crossover form $I=253.198\,x^{3/2}/(1+0.694804\sqrt x)$, $x=10/r_s$, gives 2504 there and passes through a slope of $4/3$ near $r_s=19.3$. It was a guess that fitted, with two parameters. See [README.md](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-mixed/README.md).
- At $r_s=8$ the value fits and the measured local slope is $1.142\pm.096$ (E-068).

**In the code:** [star_law.py theory](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/star_law.py#L6-L14), [exponent.py factor](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/exponent.py#L9-L32); fits in [slope.json](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/residual/slope.json) and [all.json](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/residual/all.json).
