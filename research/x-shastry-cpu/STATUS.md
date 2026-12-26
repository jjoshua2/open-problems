# X-shastry-sutherland-cpu-route checkpoint 2 (2026-12-25 23:17 ET)

Energies per site in S.S units (leaderboard per-site units). Route of #244: projected pair state trained by SR from a pi-flux sea in a staggered field (init=neel, 400 steps, S=2000, seed 1), then the second-order local-energy factor tuned by scan.py.

## ShastrySutherland/square_144_P_J0.7_Jd1 (to beat -0.38359354(182), the open entry of yiannosste)

- Host: -0.381148(120).
- Second-order factor, reweighted on 1,280 samples: -0.386414(177). tw = [0.55419, -54.9717, 64.8997, 0.04716, 0.19379, 0.25, 0.5, 3.2790].
- Direct sampling (measure2.py, 32 chains x 200): seed 11 -0.385956(106); seed 22 -0.386076(131). Inverse-variance combination -0.386003(82).
- Margin against -0.38359354: seed 11 -0.002362 (z 22.0), seed 22 -0.002482 (z 18.8), combined -0.002410 (z 28.6). Evidence: our own sampling.
- Packaged in entry_ss12_07/ (state.npz JAX, state.bin C++, configs.npz). JAX against C++: 1.1e-11 on 20 configurations, 1.1e-8 max along a chain of 200 exchanges, no sign differences.
- logpsi-check (v1.14.3, JAX state): pass, max |d log|psi|| 7.1e-15, phase 0.
- Short-budget v1.14.3 op_verify, seed 2, second sampler, --min-samples 8192, C++ state: started 22:53 ET, still running at this checkpoint with no output yet (log buffered). Result to be added.

## ShastrySutherland/square_144_P_J0.8_Jd1 (listed -0.449078)

- Host -0.442418(172). Second-order factor reweighted -0.446844(192).
- Direct seed 11: -0.435266(9950), spoiled by rare high local energies (random-start half -0.424812(19847); stored half -0.445721(833)). A separate diagnostic sample: median -0.44641, mean -0.44521, largest -0.181.
- Above listed. Not a winner.

## ShastrySutherland/square_196_P_J0.8_Jd1 (listed -0.448929)

- Host -0.442276(112). Second-order factor reweighted -0.446851(207). Above listed by about 0.0021 on the reweighted estimate. Direct seeds not yet run.

## Earlier

- square_100_P_J0.8_Jd1: direct -0.445764(409) and -0.443533(2052), above listed -0.449342.

Peak RSS: op_verify 634 MB (VmHWM), its isolated state process 209 MB, fits about 100 MB.

## research-stable 2.1 check (2026-12-26 11:29 ET)

- Index held at `00d247d8835c` while the score runs. Pin: research-stable `71ff5a2be62c` (2.1). Evidence class: research only.
- logpsi-check, JAX state: pass, max |d log|psi|| 7.1e-15, phase 0.
- logpsi-check, C++ `libfast.so`: pass, max |d log|psi|| 1.1e-11, phase 0.
- Earlier short-budget v1.14.3 score, seed 2, second sampler: E/site -0.38616389(2994e-8), actual n_samples 65536, qualified True, status warn. Hill tail index 1.99 (sigma unreliable), rhat warn 1.0197, thermalisation warn, modes warn. Margin vs the value to beat -0.38359354(182): -0.002570, 13.9 combined SE. physics_gates null.
- research-stable 2.1 `op_verify.py score --seed 1 --min-samples 8192`, C++ state, PID 2995630, started 10:12 ET, still running at 11:29 ET (1 h 16 min). No `.progress` file yet and no scorecard. Not killed. `J1J2/square_256_P_0.6` logpsi-check and score not started, because only one op_verify may run at a time.
