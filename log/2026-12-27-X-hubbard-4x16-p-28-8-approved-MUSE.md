---
item: X-hubbard-4x16-p-28-8-approved-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-27
outcome: failed
evidence: unmodified upstream verifier v1.14.3 reduced score, 8192 samples
---

# Hubbard/rectangular-4x16_64_P_28_8 — FAILED (measured above listed), no PR

Mark post-warning approval verbatim: "Yes, go ahead processing and
running that cloned code anyway: @88aecb7 hubbard-backflow
build/train/measure 4x16 periodic 28+28 U8 AF + stripe starts + response
fits @cb3a6b4, rectangular-4x16_64_P_28_8". Claimed
X-hubbard-4x16-p-28-8-approved-muse on research-index first (bf2d3b7),
tagged Muse / Muse Spark 1.3; no open PR on cell rechecked.
Engine reused from 22_4 lane's built @88aecb7 extract; tables from
8x8_28_8 packaged state, displacement-mapped to 4x16 via mf.tables.

Bar: listed -0.766455(14)/site (ACE), extrapolated record -0.76748.

Starts screened (own sampling, 64 chains): AF m=0.3 -0.750120,
m=0.5 -0.751200, m=0.7 -0.746268; stripe lam8 m=0.4/V=0.1 -0.757144,
lam16 m=0.4 -0.755187, lam8 m=0.6/V=0.15 -0.757008. Stripe-8 best.

Training (pairtrain d-channel field 0.03 reg 0.1):
- stripe8: 128x8 40 steps psi0 ~-0.7602 readout; continued 192x8
  lr0.6 50 steps, plateau ~-0.7604.
- AF m=0.5: 128x8 25 steps, ~-0.7560 readout, dropped.

Response fits: on it40 psi0 CV gain -2552±413 µ/site, direct own
-0.762727±604; on continued psi0 (20x128 features) CV gain
-1929±230 µ/site, direct own -0.762965±665 (best state, packaged
make.py 4 16, state.npz sha256
f64139193fd241fa10f6bb743c4fbc0e45bbe95323b63b34ec9c5734e56f1ea3).

Official measurement: unmodified upstream verifier v1.14.3 (83528b6)
via verify.py --upstream score, seed 2026122766, 8192 samples,
sandbox off disclosed: **-0.76303334 ± 0.00023003 /site**, status
warn (rhat/ess/tails/modes), qualified True, beats_qmbl_bar False.
That is ~3,422 µ/site above listed (~14.7 sigma). No --second
(decisively above), no PR.

Interpretation: ACE listed bar is strong; recipe plateaus ~3.4k
µ/site short despite a large response gain. Retry needs a better
psi0 (longer/larger uncontended joint training incl. response, or
different order/method), not more response rounds. Artifacts:
~/workspace/qmbl-hubbard-sibling-muse/run/ (fit_stripe8b.npz,
package_fit/, score_fit.json, train logs).
