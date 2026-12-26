# X-shastry-sutherland-cpu-route checkpoint (2026-12-25 22:46 ET)

Route of #244 (research/weak-magnets at 467d8503): projected pair state, SR on CPU from a pi-flux sea in a staggered field (init=neel), then the second-order local-energy factor. Energies below are per site in S.S units, the units of the leaderboard per-site values (the verifier stores Pauli totals: E_verifier = 4 E_route).

## Local energy against the v1.14.3 ShastrySutherland operator (check_eloc.py, 24 random Sz=0 configurations)

| instance | bonds | max |4 E_route - E_verifier| (host, random f) |
|---|---|---|
| square_100_P_J0.8_Jd1 | 250 = 250 | 2.5e-11 |
| square_144_P_J0.7_Jd1 | 360 = 360 | 9.0e-12 |
| square_144_P_J0.8_Jd1 | 360 = 360 | 1.0e-11 |
| square_196_P_J0.8_Jd1 | 490 = 490 | 3.8e-10 |
| square_256_P_J0.7_Jd1 | 640 = 640 | 4.5e-8 |
| square_256_P_J0.7_Jd1, #244 second-order state | | 6.5e-7 |

The bond lists and couplings agree exactly with the verifier's (the "identical False" printed by check_eloc.py came from comparing integer and float tuples; fixed to allclose, and the exact tuple comparison is True).

## square_100_P_J0.8_Jd1 (listed -0.449342(4))

- Host, 400 SR steps, seed 1: -0.442479(204) (fit measurement), -0.442324(155) (scan).
- Second-order factor, tuned on 1,280 samples: reweighted -0.446979(364).
- Direct sampling of that state, 32 chains x 150 samples: seed 11 -0.445764(409); seed 22 -0.443533(2052) (large error, heavy tails).
- Both seeds are above the listed value. Not a winner; no verifier run.

## square_144_P_J0.7_Jd1 (to beat -0.38359354(182))

- Host training, seed 1, 400 steps: still running at this checkpoint (about -0.3804 at step 280).

Not started: square_144_P_J0.8_Jd1, square_196_P_J0.8_Jd1, and the larger J=0.8 cells. square_64_P_J0.8_Jd1 is left alone while X-effort-trial is open.
Peak RSS of these runs: under 0.1 GB for the fits (VmHWM 65-80 MB); the checks with NetKet about 0.45 GB.
