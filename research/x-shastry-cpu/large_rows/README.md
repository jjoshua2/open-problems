# Large Shastry-Sutherland rows, CPU route (2026-12-26 evening ET)

Evidence: our own sampling and earlier verifier runs. No new verifier run in this checkpoint.
Working directory (outside the branch): /workspace/x_shastry_cpu/big. The queued square_144 POLY=0.5 job (PID 3310090, entry_ss12_07_poly05) was not touched.

## Bond lists

Against /workspace/hubbard/qmbl/data/ShastrySutherland, as sets of (i, j, coupling):

- square_256_P_J0.7_Jd1: 640 = 640, identical.
- square_256_P_J0.8_Jd1: 640 = 640, identical.
- square_324_P_J0.8_Jd1: 810 = 810, identical.
- square_400_O_J0.8_Jd1: the periodic builder gives 1000 bonds and is wrong for the open square. cells_open.py builds setup B (dimers on plaquettes with x + y odd): 940 = 940, identical. cells.py name "sso-20x20-0.8" uses it.

## square_256_P_J0.7_Jd1 (listed -0.37642)

This row is not untouched. X-weak-magnets (Claude) already scored the second-order state on it: official v1.14.3, second sampler, seed 2, 65,536 samples, E/site -0.38607988(36), qualified with warnings (Hill 2.48, rhat 1.0205, modes). See weak-magnets/runs/ss16_second.json and branch submit-shastry-sutherland-16x16-j07-second-order-factor-20261224 (not upstream).

Direct sampling of that state (POLY = 1) and of the POLY = 0.5 variant, seeds 11 and 22, 32 chains x 300, started 22:42 ET. At 23:14 ET none had finished: the box load was 30-42, with un-niced jobs of 1.6-4 GB from other work, so these nice-19 jobs got little CPU. No direct energy or Hill index yet.

Packaged POLY = 1 state in entry256_07/ (JAX state.py, C++ libfast.so, state.npz, state.bin, configs.npz).

- JAX against C++, batch of 20: 2.9e-10.
- Chain of 200 exchanges, one call per configuration: median 1.3e-9, largest 3.1e-6, no sign differences. This misses the 1e-11 target; the cause is not diagnosed yet.
- Peak RSS of that check: 1,216,920 kB, above the 0.8 GB limit. Repackage with smaller JAX batches before any verifier run.
- Not queued for the verifier.

## J = 0.8 rows

Copying the 14x14 J = 0.8 host to 16x16 by sublattice and displacement failed: host -0.163210(540), against the 14x14 host -0.442244(114).

Host training from a pi-flux sea in a staggered field (init=neel, sym=1, 400 steps, S=2000, seed 1), still running:

- 16x16 periodic: step 70, E/N -0.43807 (training average). PID 3695221.
- 18x18 periodic: step 30, E/N -0.41615. PID 3695222.
- 20x20 open: step 10, E/N -0.32328. PID 3695223.

Earlier second-order states at J = 0.8 reached about -0.4468 (reweighted) on 10x10, 12x12 and 14x14, above the listed -0.4489 to -0.4493.

Checkpoints: the three fits share ckpt_fit.npz in the working directory, written every 10 steps. ckptsnap.sh copies it to snap_<N>.npz by size. Saved here: fit16_08_ckpt.npz (step 70) and fit18_08_ckpt.npz (step 30). The 20x20 checkpoint was overwritten before it was copied. fit.py now names checkpoints per output, which applies to future runs only.
