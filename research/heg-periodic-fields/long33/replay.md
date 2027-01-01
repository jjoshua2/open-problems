# Reproduce the long comparison

From research/heg-periodic-fields run the following compact check. Python with NumPy is sufficient. The data include the signed sums and both complete diagnostic sequences. Rescoring positions needs the private banks or a new full simulation.

```bash
export HEG_CORES=16,18,20,26
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE JAX_PLATFORMS=cpu CUDA_VISIBLE_DEVICES=''
nice -n19 taskset -c "$HEG_CORES" bash long33/verify.sh
```

Use [the native environment](../dilation33/replay.md) for full historical replication. Follow the current index and claim rules first. INDEX must point at your own clean checkout. Run each launch in a separate empty export from the indicated snapshot. Use ulimit -v 4000000 in a subshell. Log with /usr/bin/time -v. The archived seeds are for reproducing the measurements only. Use different motion and translation streams and new receipts for independent replication. Keep the seed validations in verify_long.py consistent.

* The first job at 24585d00efeb5f69d3b72e09175b3e05b6ff18a0 stopped on the sign-denominator assertion. `bash long33/launch.sh 1` used 128+32 control cycles. [Trace](failure.txt). At db573377195f270a5e9e243846acdc2b4143d540 run `run_heg long33/diagnose.py` with PYTHONPATH=matched33:dilation33:range12 prepended to the original path after the build. The failed-control JSON must be absent in that disposable copy.
* At 6684c5fc1c4094634607890a31218ea0d0d1c246 the same launch with crystal checks 2048+256 completed all controls and C11. It stopped in a diagnostic after G11 sampling. Use the original [launch metadata](interruption.txt). Binary hashes must agree. The per-run timing produces new card hashes. For an exact-seed replay with fresh files, refresh preserved.sha256 from those newly generated cards and the C11 bank only in the replay directory after checking the control and sample identities.
* At a8d430d7f40a29e14815ce643b57479c8fa326ab run `bash long33/remaining.sh 1 /absolute/previous/export` for the rest of the first batch. It checks the completed cards, configuration, binaries and C11 trajectory. Batch 2 at the same pin uses `bash long33/remaining.sh 2` in another clean export. A single use of remaining.sh with j=2 is the clean launch path. The driver checks assigned seeds and rejects prior cards in the destination. Repeat the odd-sign control with `run_heg long33/remaining.py fixture` after building and supplying the original work/dilation33/fresh128G11.npz. That control uses the archived observations only for derivative tests.
* The source, driver hashes and actual index revisions are in [receipt 1](batch1/timing.json) and [receipt 2](batch2/timing.json). Number the last two export roots long1 and long2 under base, with logs long1.log and long2.log beside them. Record the exact 40-character export revision in source.commit in each root. From a disposable analysis directory with no derived batch1, batch2, long.json, finer.json or tables.md under long33, use the final analysis source and commands below. Leave the originals intact.

```bash
source flex24/env.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=matched33:dilation33:range12:$PYTHONPATH
bash dilation33/run.sh build
run_heg long33/verify_long.py 1 --import-from "$base"
run_heg long33/verify_long.py 2 --import-from "$base" --save
run_heg long33/finer.py "$base"
run_heg long33/long_table.py --save
```

Early test harness issues are kept here for reproducibility. A probe via Python stdin picked up the project-root bridge module, the same name conflict documented in dilation33. A table script originally named report.py shadowed a grid dependency and stopped the refinement import. Its new name is long_table.py. Use scripts by file from the research root.
The first compact test used the Shared finest-step maximum bound for both states. It failed for Local. The regression now compares both measured maxima separately and still requires the stricter historical check to be flagged.
