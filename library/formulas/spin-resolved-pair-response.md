---
title: Spin-resolved conditional pair response for motion/amplitude costs
origin: ours
source: gori-giorgi-2004
models: HEG2D
status: derived
checked_how: screened oscillator reproduced in continuum to 0.1 µHa/e at 45P/22 and 50B/22; channel correction tested on archived spectral-corner M/A at rs 10 and 22, by Muse, 2026-12-23
code:
experiments: O-22, F-075, F-074
carries_to: HEG3D
carry_tried: no
added: 2026-12-23, Muse
---

$$\Delta M = I\,w_{\rm unlike}\,1.25\,(r_s/22)^2,\qquad
\Delta A = I\,(w_{\rm like}\,1.75+w_{\rm unlike}\,0.25)\,(r_s/22)^2$$
$$w_{\rm like}=(1+\zeta^2)/2,\qquad w_{\rm unlike}=(1-\zeta^2)/2$$

**Symbols:** $M,A,I$ motion, amplitude, interaction savings µHa/e (spectral corners, [collective-oscillator-costs](collective-oscillator-costs.md)); $\Delta$ is measured minus screened-oscillator; $\zeta$ polarization. Motion correction is unlike-channel only (cusp pairs that can approach); amplitude correction is mostly like-spin (exchange hole $g_{uu}(0)=0$, oscillator pair term acts where no like pairs are; constraints from [gori-giorgi-2004](../papers/gori-giorgi-2004.md)).

**Holds when:** rs=22 both polarizations within 1 SE (45P A sign fixed: pred 5.2 vs meas 9.09±4.58; 50B M pred -6.1 vs -5.94±2.21). Constant coefficients falsified at rs=10 ($\Delta A/I$ 0.34 vs 1.79); quadratic $r_s$ scaling fixed by 37P/10 $\Delta A$, then A pred -50.7 vs -50.23±6.13. Empirical fit, not a law: coefficients are eighths fitted at rs=22, scaling exponent from one cell. Spin-sweep $\Delta A$ tension ~3σ (different base). Locked rs15/rs30 predictions in the O-22 log.

**In the code:** [response.py](https://github.com/jjoshua2/open-problems/blob/c02a42d4e3700ffbcd815d998ecb2ad797b03387/research/o22-spin-pair-response/response.py) at `c02a42d`.

**Other problems** (our inference, not tested): 3D channel weights same form, cusp slopes $r_s/2$ vs $r_s/4$; coefficients and scaling must be refit.
