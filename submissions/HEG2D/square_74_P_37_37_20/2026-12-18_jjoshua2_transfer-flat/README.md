# Tangent density-scaled transferred SJB + reciprocal/quarter + flat-profile correction on HEG2D/square_74_P_37_37_20

State: base checkpoint tangent density-scaled (t=2) from the 74-balanced
rs=10 single-source portable-transfer model (no fitting at rs=20);
reciprocal motion-amplitude layer A=2P+Q/2 (p=1+rs/20=2) with quarter
radial term, plus flat-profile wavelength correction
W+(q2/4-q4/48)H(q) (mode-bank vector [1,0,0,1/4,-1/48]).
Self-contained state.py (erf/erfc via incomplete gamma for verifier
export allowlist). Packaged log-amplitude change matches research
moments f.b to ~4e-13 (4 configs).

Entrant energy -0.04623567 +/- 0.00002395 Ha/electron (24 chains x 80,
exact reweighting from base draws, flat arm ESS 0.149), vs listed
classic Tanatar-Ceperley -0.045845 and Kwon-Ceperley-Martin -0.045840
(no patunz/modern row): about 391 microHa/electron below listed.
Base transferred state alone: -0.04617354 +/- 0.00001460.

Compression safeguard: B_c worst packaged state (4 configs)
-11096/-3593/-278 at c=0.14/0.5/0.85; base-state screen
-17385/-3539/-250. Pass with huge margin. No uncapped positive
quadratic term.

AI involvement: prepared by Muse (Muse Spark) at the account owner's
direction; owner approved posting 2026-12-18.

Local verifier light score not completed on shared CPU host; not
claimed. QMBL re-measurement decides.
Verifier logpsi-check passes (4 configs, max phase diff 0).
