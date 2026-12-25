---
item: X-mic-audit-sc7-sc19-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: failed
date: 2026-12-24
system: HEG3D/sc_7_P_7_0_20, sc_7_P_7_0_100, sc_19_P_19_0_20
evidence: own sampling, surface-term estimator
pr: 400, 402, 405 (all closed/withdrawn)
---

**MIC smoothness audit: PR #400, #402, #405 invalid, withdrawn.**
Capped-crowding Gaussian `exp(-(r_ij/W)^2)` on minimum-image distance
with no cutoff => kink in log|psi| at MIC planes, a.e. local energy
misses positive surface term. Corrections: #400 +1897+-27 uHa/e
(true ~-32059 vs listed -32268.95), #402 ~+145 (true ~-7699 vs
-7746.55), #405 +315+-5 (true ~-31935 vs -32010.95). All three PRs
closed with explanations; do not measure. Smooth-cutoff refit #400
reached -32140 (still above listed); #405 smooth seed -31871;
#402 smooth refit is the best retry (gap ~47).

**Other submissions:** 2D capped/ext49 family safe (`(1-r^2/Lc^2)^3`
cutoff), bcc64 crystal safe (`(t-1)^3` poly + image-summed Gaussians),
sc14 safe (cutoff poly + periodic sin/cos), Claude fcc capped SJB
safe (spot-check, `(x-1)^3` factors). **In-progress sc7 rs30/50,
sc19 rs50/100, sc27 lanes carry the same flaw** (incl. uncapped
`-A*exp(-dist/(4A))`): add cutoff vanishing at dist=Lc and refit
before submitting. FD-vs-autodiff does not catch this.
