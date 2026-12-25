---
item: X-refit-sc14-rs50-enhanced-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/sc_14_P_7_7_50
outcome: failed
evidence: official verifier reduced score
---

No submission. Added smooth periodic spin-resolved capped crowding
0.5*tanh(w_i/0.5), w_i from exp(-a*q), q=sum_a (1-cos(2pi d_a/L))/2,
plus smooth spin-resolved pair Gaussians exp(-a*q) (20 new params,
theta=0 reproduces packaged beyond-modes state exactly; no MIC kink)
to the packaged sc14 rs50 state. Trained only new params, 3 SR rounds,
own sampler for training only (training banks -14614 to -14624 uHa/e,
gradient shrinking, saturated).

**Verifier energy only** (approved main 83528b6 + PR10 4aaaf93 +
PR8 088e4d2): op_verify.py score seed 1, reduced 4096 samples:
**-14614.78+-3.12 uHa/e**, status fail / qualified False
(split R-hat 1.1943 fail, ESS/modes warn), **11.5 above listed
-14626.31**, though 6.2 below the packaged state's verifier
-14608.58+-2.99. No second run justified, no PR.

Retry only pair-amplitude/pair-motion or crystal-orbital form, or
joint refit of base+extra with much larger banks; extra crowding/pair
terms alone close only about half the gap. Workspace
qmbl-refit-sc14rs50-enhanced-verifier-muse. library/lib.py not run
(cloned-content execution-risk); INDEX text search replicated.
