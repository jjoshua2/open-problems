# HEG2D/square_69_P_69_0_30 — transferred SJB + Gaussian + reciprocal/quarter

Entrant (direct SMC sampling, best honest estimate): -31903.64 +/- 14.13 uHa/e = -0.03190364 +/- 0.00001413 Ha/e, ~51 uHa/e below listed -31852.5 (3.6 sigma). Exact-reweighted estimate -31896.72 +/- 21.32 uHa/e (ESS 0.120) agrees within 6.9 uHa/e; details below.


Entrant (gaussian_fx arm): -31896.72 +/- 21.32 uHa/e
= -0.03189672 +/- 0.00002132 Ha/e, ~44 uHa/e below listed classic
Tanatar-Ceperley VMC SJ variational bar -31852 uHa/e.
Base state: -31853.70 +/- 9.03 uHa/e (direct, ESS 1.0),
~1 below bar. Arm exact-reweighted from 24x80 base
draws, ESS 0.120, peak 0.0295.
Route: Portable size-transfer construction (single 26e rs=30 input, no target fitting) at N=69, rs=30. No fitting at target N/rs.
Compression (packaged state, 12 configs; identical state screened on 48 configs in pipeline, parity exact): worst B_c
-11853.9/-3859.6/-313.1
at c=0.14/0.5/0.85 — pass. Parity vs state_general max|dlog| 0.00e+00.
Local verifier light score not completed (shared CPU); disclosed.
Checkpoint sha256 7aae1f7325c06f5be8409e3a585ba4ba8db59ed2409e17b69ef928f2a82fbf0f. Owner approval obtained before posting.

Direct-sampling confirmation (2026-12-20): SMC in pre-transport coordinates,
1920 particles from 24x80 base draws, adaptive lambda bridge (ESS target
0.75, stages lam 0.279/0.594/0.91/1.000), 3 Metropolis rejuvenation
steps/stage. Entrant -31903.64 +/- 14.13 uHa/e (ancestor-chain block SE;
naive particle SE 3.51), margin ~51 uHa/e vs listed -31852.5 (3.6 sigma).
Agrees with exact-reweighted -31896.72 +/- 21.32 (ESS 0.120) within 6.9.
E_loc std 153.6, median -31919.0, Hill tail alpha 2.9-5.6, R-hat approx
1.10 (ancestor chains), unique configs 1916/1920.
