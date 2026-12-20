# Transferred SJB + Gaussian correction + reciprocal/quarter layer on HEG2D/square_113_P_113_0_20

Code/checkpoint pinned at 76ed867214b2f98e207a31353581424a54e87d01 (branch heg2d-113p20-submission):
https://github.com/jjoshua2/open-problems/tree/76ed867214b2f98e207a31353581424a54e87d01/research/heg2d-rs50/neural/HEG2D-size/submission-113p20

State generated from a single 26-electron source with no fitting at
113 electrons or rs=20: size/spin/density transfer (plane-wave Jastrow p
averaged with the pure RPA-charge form), reciprocal motion-amplitude layer
A = 2P + Q/2 (p = 1 + rs/20) with quarter radial term, and Gaussian
wavelength correction f=x. Self-contained state.py is functionally identical
to the research state_general.py used for the measurement (diff: docstring,
instance guard, pc=2 literal). erf/erfc via incomplete gamma for the
verifier export allowlist.

Entrant energy -0.04613128 +/- 0.00003063 Ha/electron, pooled
inverse-variance over two independent-seed exact-reweighting measurements
from base-state draws:
  seed 1794200, 24 chains x 80:  -46080.87 +/- 49.37 microHa/electron (ESS 0.061, peak 0.039)
  seed 20261220, 24 chains x 320: -46162.84 +/- 39.06 microHa/electron (ESS 0.016, peak 0.068)
Base transferred state (24x320) -45986.95 +/- 11.48 microHa/electron,
above listed; the reciprocal/Gaussian arm correction is essential.
Gaussian gain vs reciprocal-only arm: 46.5 +/- 8.5 microHa/electron
(paired, 24x320); 24.7 on the 24x80 set.
Listed rows: a single row, Tanatar-Ceperley 1989 VMC SJ variational
-5.20139 +/- 0.000565 Ha total (-46030 +/- 5 microHa/electron).
No patunz/modern row. Entrant is about 101 microHa/electron below listed
(about 3.3 sigma combined).

Compression safeguard: packaged-state B_c screen on 24 configs worst
-25640.33 (c=0.14), -8109.94 (0.5), -627.94 (0.85) — pass with large
margin, consistent with the earlier full-state screen
(-25644/-8153/-644). No uncapped positive quadratic term.
Packaged-state parity vs research state_general.py: max |dlog psi| = 0.0,
signs equal. Logpsi finite, signs +/-1 on 24 configs (configs.npz).

Local verifier light score / direct sampling of the arm state not completed
on this shared CPU host (113-electron local energy is expensive; disclosed);
maintainer re-measurement decides. Arm energy is exact reweighting from
base draws at low ESS (0.016-0.061), so the entrant SE is large and the
reweighting tail is heavy (peak weight up to 0.068).

AI involvement: AI systems under the account owner's direction (incl.
Muse) derived, tested and packaged this state; posting requires owner
approval.
Checkpoint sha256 a01aa71d59834bd4d4a677f1db1df40b0369f6d458f98666c36985dfe25dd1cb
