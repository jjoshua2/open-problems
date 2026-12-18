# Transferred SJB + Gaussian correction + reciprocal/quarter layer on HEG2D/square_37_P_37_0_10

State generated from a single balanced 26-electron source with no fitting at
37 electrons or rs=10 (research archive HEG2D-size, WAVES.md test10p, prospective
test): size/spin transfer to 37 polarized, reciprocal motion-amplitude layer
A = 1.5P + Q/1.5 (p = 1 + rs/20) with quarter radial term, and Gaussian
wavelength correction f=x. Self-contained state.py reproduces the research
wave_state log psi to 1.4e-14 (erf/erfc via incomplete gamma for verifier
export allowlist).

Entrant energy -0.08483371 +/- 0.00003585 Ha/electron (24 chains x 80,
archive paired measurement), vs listed patunz SJB -0.08464121 and classic
Tanatar-Ceperley -0.084405: about 193 and 429 microHa/electron lower.
Gaussian gain vs H/3 was 14.98 +/- 2.77 microHa/electron.

Compression safeguard: B_c screen on 16 archived configurations (centroid
scaling) worst -2065 (c=0.14), -638 (0.5), -57 (0.85); earlier archive screen
-850/-388/-100. Pass with large margin. No uncapped positive quadratic term.

Verifier logpsi-check passes (16 configs, max phase diff 0). Full local
verifier score not completed on CPU host; submitted for maintainer
re-measurement.

AI involvement: AI systems under the account owner's direction derived,
tested and packaged this state; owner approved submission.
