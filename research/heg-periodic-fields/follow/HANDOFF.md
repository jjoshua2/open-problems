# CPU replay and next experiments

From the local branch heg-periodic-fields, use a clean worktree per job. Avoid sharing compiled libraries or raw banks during a rebuild. Requirements are Linux, Python 3, NumPy, SciPy, g++ with OpenMP and libopenblas development files. The tests use float64, no GPU and at most 16 OpenMP threads. Each command below runs separately.

```bash
cd research/heg-periodic-fields
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=16 OMP_WAIT_POLICY=PASSIVE
export PYTHONPATH=follow:release:winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
bash follow/replay.sh verify
bash follow/replay.sh sample128
bash follow/replay.sh all
```

* **verify** is the first choice for Grok or Muse. It builds the libraries, samples both 3D fits independently using new seeds 590100 and 590200, then runs NumPy checks. The recommended evaluator is **common.BCC("refine")**, which layers the complete 94 weights in [refine.json](data/refine.json) on [fits1](../release/data/fits1.json). Use spin-up first, scaled coordinates in units of 90 bohr, 27 + 27, final Gamma. The output of ev is the pinned amplitude and derivatives. Use project to obtain zero-momentum matrix elements and normalize by summed signed weights. The native determinant alone omits the density correction. Check the body-center translation and spin raising in a separate implementation. Target consistency with [the long direct test](data/confirmed.json). Allow roughly 3–6 min on this host.
* **sample128** builds from archived parameters and runs both final twists with global assignment moves. It uses seeds 572000 and 573000, 1300 burn, 16 × 640 at stride five. It also scores the radial correction and measures order. Budget 10–15 min total here. Require stable start, time and kinetic checks before judging the energy. An informative follow-up is halving the Langevin step with four times the trajectory length at 11, checking the drift and wrap derivatives by finite differences on the actual 128 configurations.
* **all** reproduces the campaign, including the old long confirmation, then overwrites research JSON files with fresh outputs. Starting with an empty work directory is safest. The script skips parent raw banks when they already exist, so only reuse banks produced from the listed commands. Allow 25–50 min, 2 GiB RAM and 1 GiB scratch as planning estimates, with extra time under contention. The original long A/B/C cost 256 s. First density fit evaluations A/B/C cost 167 s and the initial refined pair 91 s. Peak RSS for each of these sampling processes was below 320 MiB. Sampling records contain per-job timings. Different math libraries or roundoff may change trajectories after an acceptance decision.
* These are research runs. No submission or publication step is involved. The fresh seeds for verify and sample128 are reserved for the next round. The component commands of all were run during development. A clean end-to-end invocation of the entire wrapper remains a replay test.

## Next decisions

1. Refit the amplitude of the original winding and the new singlet with the same density basis, metric budget and independent streams. Compare the paired scalar gains within each family and direct energies between them. This isolates more of the optimization difference.
2. On the new singlet, refit localization, a soft virtual orbital, cross-sublattice tails and the two displacement coefficients while eliminating the 94 amplitude directions with the Schur complement. Use a two-sided translation bridge for the moving zeros. Keep the repaired cusp as a separate control. Compare .65 and .85 with a compensating smooth radial term on the same refined parent.
3. For 2D, add the frozen radial correction directly to the sampler, including the gradient and Laplacian. Test at 128 on new chains before optimizing a full 2D density basis. Hold out a third size. At 108 include the right Euler phase for the noncollinear parent. Compare against independently optimized fluid and crystal controls of the same twist. A stripe-fixed axis is a confounder for orientational order.
