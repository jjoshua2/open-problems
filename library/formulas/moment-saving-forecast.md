---
title: Predicting transferred savings with a fixed-state identity and a fitted ratio
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Calibrated on Flex A5 to A8 at 128/31 and tested on eight Refit cells, with failures retained.
code: angular-savings-grid
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

Define U as original minus corrected energy per electron in µHa. For fixed scaled parent and corrected trials, let $\Delta T$ be their kinetic difference at radius 31. At density radius r with $a=31/r$, the energy scaling identity is

$$
 U(r)=a\,U(31)+a(a-1)\Delta T.
$$

With different parents this can fail in sign of slope. For a second local model estimate $b=U_{\rm Wide}/U_{\rm Full}$ on independent calibration draws. Test $U_{\rm Wide}=b U_{\rm Full}$ elsewhere. For target covariance $\Sigma$ of (Full, Wide) gains and independent b, approximate residual variance by $(-b,1)\Sigma(-b,1)^T+U_{\rm Full}^2\operatorname{var}(b)$. Keep the within-calibration covariance in b as well. Different tests share calibration uncertainty.

At polarized 128/31 the fitted multipliers are 1.7001 ± .0035 fluid and 1.6928 ± .0058 crystal. Applying them at 64 and 128 from 30 through 33 missed some fluid targets by over seven errors. These are empirical fits. [Kinetic prediction](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/carry.py#L26-L57) · [fractional prediction](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/widecarry.py#L42-L71) · [residuals](https://github.com/jjoshua2/open-problems/blob/30706fbc0ba7d15340b2aeb8bd39a5e63e695f25/research/heg-periodic-fields/flex24/grid.md). Using this as a comparison protocol for other Coulomb models is our inference.
