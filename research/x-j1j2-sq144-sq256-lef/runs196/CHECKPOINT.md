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
