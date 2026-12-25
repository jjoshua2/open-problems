---
item: X-refit-sc19-rs100-smooth-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: failed
date: 2026-12-25
---

Smooth-cusp refit HEG3D/sc_19_P_19_0_100, no submission.
Seed #407 params (closed, MIC cusp kink), cusp distance replaced by smooth periodic r_eff=(L/pi)*sqrt(sum_a(1-cos(2pi d_a/L))/2); crowding already smooth. Own sampler training only: seed bank -7688.38+-2.85 uHa/e (vs invalid claimed -7741.18, MIC correction ~53), 6 SR rounds plateau fresh -7682.4/-7688.7.
Official verifier only for energy: op_verify.py score (approved main 83528b6 + PR10 4aaaf93 + PR8 088e4d2 merged), seed1 reduced 8192: -7691.72+-1.31 uHa/e, status fail qualified False (rhat 1.1076 fail, modes warn weight 0.702, ess warn). 25.9 above listed -7717.605. Resolved negative for this form; retry only pair-amplitude/crystal orbitals or much longer SR with mode-mixing sampler. Workspace qmbl-refit-sc19rs100-smooth-muse (train.log, verifier-score1.json/log, pkg/state.py+params.npz). library/lib.py not run, INDEX replicated.
