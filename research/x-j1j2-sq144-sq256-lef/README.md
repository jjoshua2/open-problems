# X-j1j2-sq144-sq256-lef (checkpoint 2026-12-25 23:04 ET)

Energies per site, S.S. units. Research sampling with the projected pair state and two exact Lanczos steps.

## J1J2/square_144_P_0.6 (listed -0.47715)
Direct measurements of the two-Lanczos state:
- seed 11: -0.477167(76)
- seed 22: -0.477310(59)
- seed 33: -0.476802(361). One chain (index 21) has rare high local energies; the mean is kept.
- seed 44: -0.477237(131)
Inverse-variance pool of all four: -0.477247(44), 0.000097 below listed, 2.24 SE. Not more than 3 SE below, so not packaged.

## J1J2/square_256_P_0.6 (listed -0.47656)
- Continuation training measured host -0.473059(133).
- Two Lanczos steps, reweighted: -0.477146(97), held-out -0.477106, t 0.5580, s 0.0593.
- Direct seed 11: -0.477018(196). Direct seed 22: -0.476999(99).
- Inverse-variance pool: -0.477003(88), 0.000443 below listed, 5.01 SE.
- Packaged in entry256_06/. JAX vs C++ max log|psi| difference 1.7e-11; chain of 200 exchanges max 1.0e-7, no sign differences.
- logpsi-check and short-budget op_verify waiting: another op_verify (Shastry-Sutherland) is running.

square_196_P_0.6 not started, because square_144_P_0.6 is not a >3 SE win.

## Verification hold (2026-12-25 23:11 ET)

Another process is still running v1.14.3 `op_verify score` (Shastry-Sutherland square_144, pid 2927891, started about 22:53 ET). `logpsi-check` and the short-budget score of the packaged `square_256_P_0.6` state were not started, so only one `op_verify` runs at a time. The packaged files are in `entry256_06/`.

## Verification hold (2026-12-26 11:29 ET)

The research-stable 2.1 score of `ShastrySutherland/square_144_P_J0.7_Jd1` (PID 2995630, started 10:12 ET) is still running and has written no scorecard. `logpsi-check` and `verify.py score --min-samples 8192` for the packaged `square_256_P_0.6` state were not started, so only one `op_verify` runs at a time. No new energy.
