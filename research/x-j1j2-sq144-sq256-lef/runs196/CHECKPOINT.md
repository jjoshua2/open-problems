# Checkpoint 2026-12-26 20:05 ET (research only)

## J1J2/square_256_P_0.6, research-stable 2.4 (pin 4f7505e76178), entry256_06/rs24/
- probe JAX: pass (repeat, generic_local_energy_finite n=3, 8/8 finite). probe C++ libfast.so: pass, same checks.
- logpsi-check JAX: pass, max |d log|psi|| 2.8e-14. C++: pass, 1.7e-11. Phase 0.
- First C++ score (default host chunk) was killed by a box-wide OOM at about 19:27 ET (C++ state child held 2.2 GB: one cached slot per chain x replica, 4096 x ~0.5 MB). Log kept as score_cpp_seed1_s8192_oomkilled.log.
- JAX score reached 12.8 GB RSS in the scorer; stopped by us at 19:30 ET to protect the box. Log kept as score_jax_seed1_s8192_stopped_12GB.log.
- C++ score with --host-chunk 256 restarted 19:30 ET: seed 1, --min-samples 8192, under flock /tmp/op_verify.lock. op_verify PID 3238441 (~0.82 GB), C++ child 3238452 (~0.17 GB). Still in the first local-energy pass ("streaming connected configurations"), no progress file yet, no scorecard.
- Environment: /workspace/hubbard/venv/bin/python with PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site (netket 3.22.4); the venv alone lacks netket.

## J1J2/square_196_P_0.6 (listed -0.47678 per site), runs196/
- fit seed 1, 160 steps: host -0.472974(161). Continuation seed 2, 120 steps: -0.472760(158).
- two Lanczos steps on continuation host: -0.477002(101), held-out -0.476523, t 0.4542 s 0.0366 (two196_06.npz).
- two Lanczos steps on seed-1 host: -0.477092(172), held-out -0.476613, t 0.5348 s 0.0471 (two196_06a.npz).
- Direct measure2.py of two196_06.npz, 32 chains x 200, seeds 11 and 22: running since 19:57 ET (PIDs 3272840, 3272844).

## Update 2026-12-26 20:10 ET
- Direct measure2.py of two196_06.npz (32 chains x 200): seed 11 -0.477001(58), seed 22 -0.477063(56). Inverse-variance pool -0.477033(40) per site, 0.000253 below listed -0.47678, 6.28 SE. Our own sampling.
- Packaged in entry196_06/ (state.npz JAX, state.bin C++, configs.npz, state.py). JAX against C++ 1.3e-11 on 20 configurations; chain of 200 exchanges max 4.0e-8, no sign differences. Peak RSS 878 MB.
- entry196_06 probe (C++, JAX) and logpsi-check queued behind /tmp/op_verify.lock (check196.sh).
- 16x16 C++ seed-1 score (PID 3238441) still running, no scorecard.

## Update 2026-12-26 20:17 ET
- A second box-wide OOM at 20:13:50 ET killed the 16x16 C++ seed-1 score (PID 3238441, about 43 min in, no scorecard) and the queued 14x14 checks. Other workers' processes of 3.5-4.4 GB were killed in the same event.
- entry196_06 research-stable 2.4 checks (research only): JAX probe pass (8/8 finite); JAX logpsi-check pass, max |d log|psi|| 2.6e-13, phase 0. The first C++ probe failed only because libfast.so had not been copied into entry196_06; after copying it, C++ probe pass (8/8 finite), C++ logpsi-check pass, max |d log|psi|| 1.3e-11, phase 0.
- 16x16 C++ seed-1 score restarted at about 20:16 ET, same command (--host-chunk 256, seed 1, 8192), op_verify PID 3299286, C++ child 3299313.

## Update 2026-12-26 20:43 ET
- 16x16 C++ seed-1 score (PID 3299286, child 3299313) still running after 27 min, still in the first local-energy pass, no progress file, no scorecard. RSS about 0.84 GB + 0.17 GB.
- 14x14 J2=0.6 score not started; it should be queued behind the lock after the 16x16 score (and its second seed, if run).
