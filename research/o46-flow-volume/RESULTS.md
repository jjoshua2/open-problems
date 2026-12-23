# O-46: block+probe flow determinant at larger N (synthetic, research only)

Own implementation from `library/formulas/flow-volume-local-blocks.md`
(E-166). No cloned code run. Synthetic step Jacobians
A = I + H/8, H = Hessian of a pair potential
phi(r) = (a0/N) exp(-r^2/(2 s^2)), s = 1.4/sqrt(N) (fixed physical range),
random points on a torus, minimum image, cutoff 3s. H annihilates
translations; A symmetric positive definite at all strengths used.
N = 50, 100, 200, 400; a0 = 0.05..1.0 (step strength). a0 = 0.05 gives
per-step probe relative sd 0.14% at N=50, near E-166's 0.11% for the
8-step product at N<=50; a0=1 is a deliberately strong step (46%).

Repeat: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scan.py`
(and `o46.py` for 3 seeds at a0=1). Outputs `scan.json`, `results.json`.

## Checks
- Determinant identity det A = det T * prod det D_i / det S: error < 6e-13
  in log at all N, a0.
- Probe mean / det T = 1.0000-1.0026 (200k probes, eigenbasis);
  Monte Carlo relative sd matches the exact
  log(E R^2/(E R)^2) = -1/2 sum log[1-(1-c_j^2)^2] formula to <1%.
- tr T = 2N exactly.

## Scaling (seed 0; a0=1, 3 seeds, agrees)
- Fourth-power sum per particle sum_j (t_j-1)^4 / N is ~constant in N
  at fixed strength (rises ~20% from N=50 to 400; log-log slope ~0.11
  at a0=1): 7.7e-8, 7.4e-8, 8.4e-8, 9.4e-8 at a0=0.05;
  0.021, 0.019, 0.023, 0.025 at a0=1.
- Hence log-noise per particle is constant and total log-noise grows
  linearly in N: relative sd = sqrt(exp(N*l)-1), l = lognoise/N.
  A per-particle bound does not give a uniform total-noise bound.
  At E-166-calibrated strength (l ~ 2-4e-8/step) this is still tiny:
  extrapolated 8-step relative sd at N=400 is ~0.3-0.4%. At a0=0.2
  (l~1e-5) it is 6.5% per step at N=400; at a0=1, 211%.
- lognoise approx (1/2) sum (t_j-1)^4 for weak steps (ratio 0.48 at
  a0=0.05), as the expansion predicts.
- Solver iterations ~flat in N, grow with strength: CG 5-6 iters at
  a0=0.05, 13-15 at a0=1 (tol 1e-10); Taylor terms for exp(T-I) 6 and
  13-14 respectively.
- Timing (1 thread, Python/scipy sparse matvecs, median of 5):
  probe 1.9-3.8 ms (a0=0.05) to 3.9-7.9 ms (a0=1) for N=50..400;
  dense slogdet 0.29, 2.1, 17, 121 ms. Crossover near N~100-200 in
  this unoptimized implementation; probe time is overhead-dominated
  (sublinear slope), dense slope 2.9.

## Caveats
Synthetic Jacobians, not saved configurations of a real state; strength
calibration to E-166 is by noise level only. End-to-end timing inside a
sampler (shared probes, slope estimator, mesh matvec) still unmeasured.
Next: repeat fourth-power measurement on saved configs of a >=100e state.
