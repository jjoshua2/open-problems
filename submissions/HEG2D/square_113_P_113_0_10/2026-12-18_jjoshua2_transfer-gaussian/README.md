# Transferred SJB + Gaussian correction + reciprocal/quarter layer on HEG2D/square_113_P_113_0_10

Code/checkpoint pinned at 01f03887e161510e51dfa481e94fad2b9d2e2a48 (branch heg2d-113p10-submission):
https://github.com/jjoshua2/open-problems/tree/01f03887e161510e51dfa481e94fad2b9d2e2a48/research/heg2d-rs50/neural/HEG2D-size/submission-113p10

State generated from a single 26-electron source with no fitting at
113 electrons or rs=10: size/spin/density transfer (plane-wave Jastrow p
averaged with the pure RPA-charge form), reciprocal motion-amplitude layer
A = 1.5P + Q/1.5 (p = 1 + rs/20) with quarter radial term, and Gaussian
wavelength correction f=x. Self-contained state.py is functionally identical
to the research state_general.py used for the measurement (diff: docstring,
instance guard, pc=1.5 literal). erf/erfc via incomplete gamma for the
verifier export allowlist.

Entrant energy -0.08427037 +/- 0.00010298 Ha/electron (24 chains x 80 base
draws, exact reweighting, ESS 0.123, peak 0.0243). Base transferred state
-84106.22 +/- 49.24 microHa/electron; Gaussian arm gain vs H/3 arm
37.38 microHa/electron (point estimate).
Listed rows verified 2026-12-18 against upstream leaderboard data
(data/HEG2D/square_113_P_113_0_10.json): a single row, Tanatar-Ceperley
1989 VMC SJ variational -9.488045 +/- 0.00226 Ha total
(-83965 +/- 20 microHa/electron). No patunz/modern row. Entrant is about
305 microHa/electron below listed (about 2.9 sigma combined).

Compression safeguard: full-state B_c screen worst -18371.63 (c=0.14),
-5791.33 (0.5), -447.98 (0.85); packaged state on 16 configs worst
-18251.77/-5660.64/-406.74, parity vs research state exact (max dlog 0.0) —
pass with large margin. No uncapped
positive quadratic term.

Verifier logpsi-check passes (16 configs, max_abs_dlog_abs 4.55e-13,
max_abs_dphase 0).

Local verifier light score / direct sampling of the arm state not completed
on this shared CPU host (113-electron local energy is expensive; disclosed);
maintainer re-measurement decides. Arm energy is exact reweighting from
base draws at ESS 0.123, so the entrant SE is large.

AI involvement: AI systems under the account owner's direction (incl.
Muse) derived, tested and packaged this state; posted at owner direction.
Checkpoint sha256 b0c5133a6e3cc9ea8350a89ad08abd5ef8c5c5a3b2945e7f55510601ff8285c2
