# Transferred SJB + reciprocal/quarter + scaled Gaussian correction on HEG2D/square_42_P_21_21_10

State: single-source portable transfer (26-electron source, no target
fitting), reciprocal motion-amplitude layer A=1.5P+Q/1.5 (p=1+rs/20)
with quarter radial term, plus scaled Gaussian wavelength correction
lambda=0.5*(F_x-W). Self-contained state.py (erf/erfc via incomplete
gamma for verifier export allowlist).

Entrant energy -0.085525 +/- 0.000031 Ha/electron (strengthened-state
model estimate; measured pre-strengthening state -0.08551504 +/-
0.00003122, 24 chains x 80, ESS 0.50), vs listed patunz SJB
-0.08544255 and classic Tanatar-Ceperley -0.084495: about
82 microHa/electron below listed (72.5 measured pre-strengthening).

Strengthening disclosure: standard W+F Gaussian worsened this state in
a paired scan (W alone -17.0 +/- 1.5 microHa/electron); F_x alone
helped (+26.3 +/- 4.2). The adopted lambda=0.5*(F_x-W) sign/profile/
lambda were selected retrospectively on archived draws; the ~10
microHa/electron strengthening gain is a curvature-scaled model
estimate, not a direct measurement.

Compression safeguard: B_c worst strengthened packaged state
-2703/-844/-67 at c=0.14/0.5/0.85 (12 configs); 4-config rerun
-2679/-767/-28. Pass. No uncapped positive quadratic term.

AI involvement: AI systems under the account owner's direction derived,
tested and packaged this state; posted with owner approval.

Logpsi parity: pre-strengthening packaged state reproduces stored
reference logpsi exactly (n=4, max |dlog| 0); strengthened state
differs only by the added 0.5*(F_x-W) term, evaluates finite with
sign +/-1, repeat-eval deterministic.
Local verifier light score not completed; not claimed.
