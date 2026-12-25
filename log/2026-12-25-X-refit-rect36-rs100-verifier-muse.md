---
item: X-refit-rect36-rs100-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
date: 2026-12-25
system: HEG3D/rect-3x3x2_36_P_18_18_100
outcome: failed
evidence: official verifier reduced score
---

No submission. Enhanced smooth refit seeded from Muse rect36 rs80
params as data only (extra smooth periodic spin-resolved crowding /
pair-Gaussian terms exp(-a*q), q=sum_a (1-cos(2pi d_a/L_a))/2, zero
at seed; no MIC kink), 12 SR rounds, own sampler training only
(training banks -7408 to -7593 uHa/e, reweighted screens to -7668;
fresh/crowded own-sampler checks stopped for cost, not used as entry
energies). Several extra params saturated at the +-8 clip (bounded
tanh forms, state still defined).

**Verifier energy only** (approved main 83528b6 + PR10 4aaaf93 +
PR8 088e4d2): op_verify.py score seed 1, reduced 8192 samples:
**-7573.05+-2.88 uHa/e**, status fail / qualified False
(split R-hat 1.1085 fail, ESS/modes warn; all physics gates pass
incl. kinetic_paths, kinetic_estimators, compression, continuity,
Madelung), **119.8 above listed variational -7692.87** (MP-NQS).
No second run justified, no PR.

Retry only pair-amplitude/pair-motion or crystal/site orbitals;
plain+extra smooth SJB gap ~120 uHa/e at rs100, similar to rs50
(203 above) and rs80 (119 above) verifier gaps. Workspace
qmbl-refit-next-verifier3-muse. library/lib.py not run
(cloned-content execution-risk); INDEX text search replicated.
