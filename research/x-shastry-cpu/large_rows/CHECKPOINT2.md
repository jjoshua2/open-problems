# Checkpoint 2, 2026-12-26 23:50 ET

Evidence: our own sampling. No new verifier run.

## square_256_P_J0.7_Jd1 (listed -0.37642)

Direct sampling of the #244 second-order state (weak-magnets/data/ss16_v1.npz), 32 chains x 300, 9,600 samples per seed. Hill is the sqrt(n) estimator used in diag_tails.

| POLY | seed | E/site | Hill sqrt(n) | Hill 1% |
|---|---|---|---|---|
| 1 | 11 | -0.385958(200) | 1.63 | 1.64 |
| 1 | 22 | -0.386121(97) | 2.14 | 2.15 |
| 0.5 | 11 | -0.385770(77) | 2.44 | 2.42 |
| 0.5 | 22 | -0.385593(97) | 2.16 | 2.21 |

Inverse-variance combinations: POLY = 1, -0.386090(87); POLY = 0.5, -0.385701(60). Both are about 0.0093-0.0097 below -0.37642 (more than 100 SE).

Neither variant has Hill > 2.2 on both seeds. POLY = 1 fails both seeds. POLY = 0.5 passes seed 11 (2.44) and misses seed 22 (2.16). Not queued for the verifier.

POLY = 0.4 and POLY = 0.3, seeds 11 and 22, are still running (started 23:30 ET).

## JAX against C++ in entry256_07

The 3.1e-6 chain mismatch came from the C++ memory path, which updates the inverse along a chain of single-configuration calls. Calling the same configurations as one batch, which rebuilds each matrix, agreed with JAX to 4.7e-9.

fast.cpp now rebuilds on every single-configuration call (get always loads). The previous source is fast_orig.cpp.

Low-memory check, one configuration per JAX call, peak RSS about 304 MB:

- walk of 200 exchanges, one call each: max 2.8e-9, median 2.8e-11
- 40 random configurations, one call each: max 1.2e-9
- walk as one batch: max 4.7e-9

The remaining few 1e-9 is in the second-order factor, not the update path. It is below the verifier logpsi-check tolerance of 1e-6, but above the 1e-10 requested here. Turning off -ffast-math did not reduce it.

## J = 0.8, scans on saved host snapshots (reweighted)

| cell | snapshot | host | first order | second order |
|---|---|---|---|---|
| 16x16 periodic, listed -0.448881 | step 79 | -0.438592(131) | -0.444910(429) | -0.447026(271) |
| 18x18 periodic, listed -0.448859 | step 39 | -0.437728(140) | -0.444144(392) | -0.446085(841) |
| 20x20 open, listed -0.442928 | step 29 | -0.422995(291) | -0.427003(2639) | -0.432976(954) |

All three are still above their listed values, and the hosts are not finished.

Host fits still running, training averages: 16x16 step 180, -0.44004; 18x18 step 90, -0.43990; open 20x20 step 40, -0.42463.
