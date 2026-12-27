# Checkpoint 3, 2026-12-27 00:15 ET

Evidence: our own sampling. The research-stable 2.6 verifier run is queued, not finished.

## square_256_P_J0.7_Jd1 (listed -0.37642)

Direct sampling, 32 chains x 300, 9,600 samples per seed.

| POLY | seed | E/site | Hill sqrt(n) | Hill 1% |
|---|---|---|---|---|
| 0.4 | 11 | -0.385319(102) | 2.53 | 2.51 |
| 0.4 | 22 | -0.385309(70) | 2.31 | 2.33 |
| 0.3 | 11 | -0.385058(69) | 3.38 | 3.39 |
| 0.3 | 22 | -0.385014(97) | 2.55 | 2.54 |

Combined: POLY = 0.4, -0.385312(57), 0.008892 below listed, 155 SE. POLY = 0.3, -0.385043(56), 0.008623 below listed, 153 SE.

Both clear Hill > 2.2 on both seeds. POLY = 0.3 has the higher Hill on both seeds, so it is the packaged state.

entry256_07 now holds POLY = 0.3 in state.py and fast.cpp, with the rebuild-always single-configuration path, and the rebuilt libfast.so. configs.npz was regenerated with POLY = 0.3.

JAX against C++, one configuration per call, peak RSS about 319 MB:

- walk of 200 exchanges: max 1.6e-8
- 40 random configurations: max 1.9e-9
- configs.npz rows: max 3.5e-10
- walk as one batch: max 1.5e-8
- phase differences: 0

All are below 1e-6.

run_rs26.sh (PID 4123968) waits on /tmp/op_verify.lock, then runs research-stable 2.6 (4014328) probe for JAX and C++, logpsi-check for C++ and JAX, and score --seed 1 --min-samples 8192 --host-chunk 256 on the C++ state. At 00:15 ET it was still waiting.

## J = 0.8 scans on later snapshots (reweighted)

| cell | snapshot | host | first order | second order | listed |
|---|---|---|---|---|---|
| 16x16 periodic | step 259 | -0.441070(113) | -0.445584(375) | -0.446911(164) | -0.448881 |
| 18x18 periodic | step 129 | -0.439795(111) | -0.444180(371) | -0.445471(265) | -0.448859 |

Both remain above listed, by about 0.0020 and 0.0034.

Host fits still running, training averages: 16x16 step 280, -0.44075; 18x18 step 150, -0.43985; open 20x20 step 70, -0.42941.
