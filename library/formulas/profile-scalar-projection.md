---
title: Best single multiplier for a long-wave correction, and its shift with normalization
origin: ours
source: 
models: HEG2D
status: derived
checked_how: projection re-derived; own code gives the four locked forecasts .613, .410, .551, .532 and savings; the closed form of J_m agrees with direct quadrature to 1e-10, by Claude, 2026-12-23
code: collective-oscillator
experiments: V-060, F-073, E-067
carries_to: Hubbard, tJ, J1J2, HEG3D
carry_tried: no
added: 2026-12-23, Claude
---

$$
\lambda^*=\frac{\sum_qw_qf_q}{\sum_qw_q},\qquad w_q=\frac{10^6}{N}\left(\frac q{r_s}\right)^2S(q)H_q^2,\qquad
\Delta E(\lambda_0)=\sum_qw_q(f_q-\lambda_0)^2
$$

$$
\Delta\lambda=-\frac{K(B,H)}{K(H,H)},\qquad K(f,g)=\frac{10^6}{N}\sum_{K_+}\left(\frac q{r_s}\right)^2S(q)f_qg_q
$$

$$
J_m=\int_0^\infty q^{5/2}x^me^{-2x}\mathrm{erfc}(cq)^2dq=\frac{2\Gamma(s)}{\pi4^m}\int_0^{\pi/4}\left(\tfrac12+c^2\csc^2\theta\right)^{-s}d\theta,\quad s=\tfrac74+m
$$

**Symbols:** $H_q$, $x$, $f$ and $c$ as in [gaussian-wavelength-profile](gaussian-wavelength-profile.md), $S$ the [RPA value](rpa-charge-jastrow-2d.md). $K$ is the kinetic cost of a change of the log amplitude for frozen weights, with unlike modes dropped. $B_q=N\,\delta p_q$ is a change already made to the charge shells. The multiplier $\lambda$ sits on $H$. In the infinite gas $\lambda^*=J_1/J_0$ for $f=x$ and $J_1/J_0-J_2/3J_0$ for the flat shape. As $c\to0$ these go to $7/8$ and $91/192$.

**Two different uses, with different records:**
- **Shift $\Delta\lambda$** of the best multiplier when the charge shells change. The unknown linear force cancels, so no target data are needed. It worked at 29 and 37 electrons, $r_s=25$ (V-060), and again at 29 electrons, $r_s$ 12 and 8. At 37 electrons, $r_s=10$, it was 11 % too large. Sums run over the first eight shells only.
- **Best scalar $\lambda^*$ itself**, to replace a profile by one number. It failed on three of four cells (F-073). Keep the profile.

**Fails for:** the core-widening part. The same diagonal recipe gives the wrong sign there because high $q$ feels the pair hole. Use [pair-hole-interaction-estimate](pair-hole-interaction-estimate.md).

**In the code:** [gradient_rule.py project](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/gradient_rule.py#L23-L34), [shell_law.py shell](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/shell_law.py#L7-L27), [gaussian_moments.py terms](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-size/gaussian_moments.py#L11-L34).

**Other problems** (our inference, not tested): any linear term in the log amplitude can be projected against the existing Jastrow this way.
