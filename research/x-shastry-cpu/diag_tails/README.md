# Tail diagnosis for ShastrySutherland/square_144_P_J0.7_Jd1 (2026-12-26 evening ET)

Evidence: our own sampling (direct sampling with the C++ route, 32 chains x 400, seeds 11 and 22, 12,800 samples each). Not a verifier score.

## Cause of Hill 1.99

The heavy tail is mostly on the high-energy side (about 65-73% of the largest sqrt(n) deviations). On 25,600 direct samples the local energy reaches -0.204 per site, against a median of -0.386. Those configurations are not ratio blow-ups and not nodes of the corrected state: the corrected amplitude ratios to neighbours have median about 0.4, and |F| at the centre is moderate to large. The off-diagonal sum is only about -0.14 per site, against about -0.26 on typical configurations, while the host off-diagonal sum stays near -0.32 to -0.38. The centre is a local maximum of the second-order factor, so the neighbours are suppressed and the off-diagonal energy is lost.

The tail configurations sit more often in the polynomial (Lanczos) branch: 78% of the tail has switch a < 0.5, against 51% of all samples.

## What did not fix it (direct sampling)

- Sign-preserving smoothing sign(F) sqrt(F^2 + c^2), c = 0.15 to 0.5: Hill 1.5 to 2.4, no consistent gain. (The unsigned sqrt used by pair.cpp removes the sign of F and raises the energy to about -0.382.)
- Linear mixture Psi = psi (1 + lam (F - 1)): lam 0.5 gives Hill 2.51 and 2.16; lam 0.6 and 0.7 stay near 2.1 to 2.3.
- Caps (tanh, algebraic) on F, from reweighting only: Hill stays near 2.

## What worked: weight the polynomial branch

F = 1 + (1 - a) * POLY * (G + s' u^2), POLY = 1 in the original state.

| POLY | seed 11 E/site | Hill | seed 22 E/site | Hill |
|---|---|---|---|---|
| 1 (original) | -0.385961(75) | 2.09 | -0.386142(83) | 2.00 |
| 0.75 | -0.386074(67) | 2.23 | -0.385953(65) | 2.28 |
| 0.6 | -0.385597(85) | 2.43 | -0.385747(95) | 3.53 |
| 0.5 | -0.385388(79) | 2.93 | -0.385389(86) | 3.01 |
| 0.4 | -0.384939(124) | 3.04 | -0.384868(85) | 2.73 |

POLY = 0.5: both seeds Hill > 2.5, energy about -0.385389, which is 0.001795 below the value to beat -0.38359354(182), about 22 combined SE. Packaged in ../entry_ss12_07_poly05 (JAX state.py and C++ libfast.so, POLY = 0.5). JAX against C++: 1.9e-10 on a batch, 1.5e-7 max along a chain of 300 exchanges.

verify.py probe and score under research-stable 2.4 have NOT been run yet: the probe attempt was cut off, and /tmp/op_verify.lock was held by a J1J2/square_256_P_0.6 score.

## libfast.so stall

The stalled run was the first sampler (seed 1, no --second): parallel tempering, 256 chains x 16 replicas. Its log holds only the banner, and no --progress file was requested. At 19:18 ET the log gained a BrokenPipeError from the isolated host child (hostproc.py write_frame), which is what the child prints when the parent scorer has gone away. So the run ended because the parent was stopped, not because libfast.so reported an error. The same library finished the second-sampler seed-2 score (65,536 samples, 35 min). A hang inside libfast.so is not demonstrated; the missing progress is also consistent with block-buffered stdout and the slower tempered sampler. Not yet re-tested.
