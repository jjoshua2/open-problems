# HEG2D/square_57_P_57_0_40 — transferred SJB + Gaussian + reciprocal/quarter

Entrant (direct SMC sampling, best honest estimate): -24417.26 +/- 9.03 uHa/e = -0.02441726 +/- 0.00000903 Ha/e, ~57 uHa/e below listed -24360 (6.3 sigma). Exact-reweighted estimate -24416.35 +/- 15.53 uHa/e (ESS 0.059) agrees within 0.9 uHa/e; details below.


Entrant (gaussian_fx arm): -24416.35 +/- 15.53 uHa/e
= -0.02441635 +/- 0.00001553 Ha/e, ~56 uHa/e below listed classic
Tanatar-Ceperley VMC SJ variational bar -24360 uHa/e.
Base state: -24354.19 +/- 6.69 uHa/e (direct, ESS 1.0),
~-6 below bar. Arm exact-reweighted from 24x80 base
draws, ESS 0.059, peak 0.0419.
Route: Portable size-transfer construction (single 26e rs=30 input, no target fitting) at N=57, rs=40. No fitting at target N/rs.
Compression (packaged state, 12 configs; identical state screened on 48 configs in pipeline, parity exact): worst B_c
-9499.1/-3133.0/-260.2
at c=0.14/0.5/0.85 — pass. Parity vs state_general max|dlog| 0.00e+00.
Local verifier light score not completed (shared CPU); disclosed.
Checkpoint sha256 904729b285f204e8da6246b839f123ea3f61c28ba9c9c95cc38e415ffdd1fce9. Owner approval obtained before posting.

Direct-sampling confirmation (2026-12-20): SMC in pre-transport coordinates,
1920 particles from 24x80 base draws, adaptive lambda bridge (ESS target
0.75, stages to lam 1.000), 3 Metropolis rejuvenation steps/stage.
Entrant -24417.26 +/- 9.03 uHa/e (ancestor-chain block SE; naive particle
SE 2.47), margin ~57 uHa/e vs listed -24360 (6.3 sigma). Agrees with
exact-reweighted -24416.35 +/- 15.53 (ESS 0.059) within 0.9. E_loc std
108.1, median -24426.9, Hill tail alpha 2.3-4.2, R-hat approx 1.09
(ancestor chains), unique configs 1905/1920.
