# Transferred SJB + Gaussian correction + reciprocal/quarter layer on HEG2D/square_57_P_57_0_10

Draft only — not posted. Code/checkpoint pinned at 582d12573e8a3eb2a9ac3a71c513aa8a15fe5d3d (branch heg2d-57p10-submission): https://github.com/jjoshua2/open-problems/tree/582d12573e8a3eb2a9ac3a71c513aa8a15fe5d3d/research/heg2d-rs50/neural/HEG2D-size/submission-57p10

State generated from a single 26-electron source with no fitting at
57 electrons or rs=10: size/spin/density transfer (plane-wave Jastrow p
averaged with the pure RPA-charge form), reciprocal motion-amplitude layer
A = 1.5P + Q/1.5 (p = 1 + rs/20) with quarter radial term, and Gaussian
wavelength correction f=x. Self-contained state.py is functionally identical
to the research state_general.py used for the measurement (diff: docstring,
instance guard, pc=1.5 literal); its compression screen reproduces the
research values exactly. erf/erfc via incomplete gamma for the verifier
export allowlist.

Entrant energy -0.08446228 +/- 0.00006020 Ha/electron (24 chains x 80 base
draws, seed 1793200, exact reweighting, ESS 0.330, peak 0.0116).
Listed rows verified 2026-12-18 against upstream leaderboard data
(data/HEG2D/square_57_P_57_0_10.json): only two rows, both Tanatar-Ceperley
1989 — VMC SJ variational -4.7823 +/- 0.00285 Ha total (-83900 +/- 50
microHa/electron) and FN-GFMC projected -4.803105 +/- 0.001425 Ha total
(-84265 +/- 25 microHa/electron). No patunz SJB row. Entrant is about
562 microHa/electron below the variational row (7.2 sigma combined) and
197 below the projected row (3.0 sigma combined). Gaussian gain vs H/3 was
23.58 +/- 7.29 microHa/electron paired.

Compression safeguard: B_c screen on 48 archived configurations (centroid
scaling) worst -4495.45 (c=0.14), -1377.42 (0.5), -108.18 (0.85) — pass
with large margin, identical to the research screen. No uncapped positive
quadratic term.

Verifier logpsi-check passes (16 configs, max_abs_dlog_abs 7.1e-14,
max_abs_dphase 0; QMBL_CHILD_SANDBOX=0, own code).

Longer/direct sampling to reduce the 60 microHa/electron SE was attempted
and is not feasible on this shared CPU host in-session: full-state logpsi
for a 24-config batch took 13.3 s after compile, and a 4-config local-energy
batch (jacfwd Laplacian) did not finish within the remaining ~230 s of a
280 s timeout. Local verifier light score likewise not completed; maintainer
re-measurement (including the second measurement a claim below a projected
energy needs) decides.

AI involvement: AI systems under the account owner's direction derived,
tested and packaged this state; owner approval required before submission.
