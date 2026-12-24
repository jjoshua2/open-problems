---
title: Interpolation weight between P+Q and spectral outer amplitudes
origin: ours
source:
models: HEG2D
status: derived
checked_how: Muse 2026-12-23, fit to archived weights only (V-052), LOO; not sampled
code:
experiments: O-16, V-052, F-060, E-051
added: 2026-12-23, Muse
carries_to: HEG3D
carry_tried: no
---

$A=(1-w)(P+Q)+wA_{\rm spectral}$, $w=1/(1+\exp(-(9.40\ln(r_s/(10+10\zeta))-0.52)))$,
$\zeta$ polarization. Fitted to best weights rs10 pol .055/bal .352, rs20 .391/1, rs30 1/1
(censored); rmse .030, LOO max .150. Locked: rs15 pol .038 bal .964, rs25 pol .828.
Steepness driven by censored points; kill if direct w15pol>0.3 or w15bal<0.6.
See [spectral-motion-amplitude](spectral-motion-amplitude.md).

**In the code:** branch `o16-spectral-interpolation-muse`, folder `research/o16-spectral-interpolation/`.

**Other problems** (our inference, not tested): 3D gas.
