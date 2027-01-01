# Reproduce the shape comparison

Start at research/heg-periodic-fields on codex/heg-dilation33. For all new measurements read the current private research index, reserve the work and obey its pins and runtime constraints. No listed QMBL scorer for this cell.

```bash
export HEG_CORES=16,18,20,26
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
export OMP_WAIT_POLICY=PASSIVE CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu PYTHONDONTWRITEBYTECODE=1
nice -n19 taskset -c "$HEG_CORES" bash shape33/check.sh
```

The compact check uses Python and NumPy. It verifies the partial attempt, input and sample hashes, chain identities, signed reweighting, time and start contrasts, direct reduction, two strict stencil failures and their follow-up. To rebuild the estimators install the [native dependencies](../dilation33/replay.md) and use separate disposable exports. Set INDEX to the private checkout.

```bash
root=$(mktemp -d)
top=$(git rev-parse --show-toplevel)
pin=4f0cce6663e03f9fbd5e8fedc8d8fbb0ef03fbb6
resume=89e0a949853c2f24cf984f4798b5ac6db199e477
for j in 1 2; do
  sh "$INDEX/start.sh" --check || break
  mkdir "$root/shape$j" || break
  git -C "$top" archive "$pin:research/heg-periodic-fields" | tar -xf - -C "$root/shape$j"
  echo "$pin" > "$root/shape$j/source.commit"
  (cd "$root/shape$j" && ulimit -v 4000000 &&
    nice -n19 taskset -c "$HEG_CORES" /usr/bin/time -v bash shape33/launch.sh "$j") \
    > "$root/shape$j.log" 2>&1 || break
done
```

The historical batch 2 completes the controls and C11 and then stops at the G10 absolute tolerance. Inspect the actual error before the following reproduction. Use a new directory. The resume requires precisely the preserved C11 bank, the same toolchain, native hashes and streams. It keeps all four earlier control cards. It does not treat this as a new independent observation.

```bash
later=$(mktemp -d)
mkdir "$later/shape2"
git -C "$top" archive "$resume:research/heg-periodic-fields" | tar -xf - -C "$later/shape2"
echo "$resume" > "$later/shape2/source.commit"
(cd "$later/shape2" && ulimit -v 4000000 &&
  nice -n19 taskset -c "$HEG_CORES" /usr/bin/time -v bash shape33/resume.sh \
  "$root/shape2/work/shape33/batch2/C11.npz") > "$later/shape2.log" 2>&1
```

The following derivative replay uses the final analysis code in a disposable copy containing the archived batch directories. Omit tails1.json, tails2.json and divergence.json **from that copy**. The bank paths must match their recorded digests. To import regenerated observations instead, also omit both batch directories and direct.json, then use the two commented import commands first.

```bash
source flex24/env.sh
export PYTHONPATH=shape33:response33:matched33:dilation33:range12:$PYTHONPATH
bash dilation33/run.sh build
bash response33/run.sh build
# run_heg shape33/verify_shape.py 1 --import-from "$root"
# run_heg shape33/verify_shape.py 2 --import-from "$later" --save
run_heg shape33/tails_shape.py "$root" 1
run_heg shape33/tails_shape.py "$later" 2
run_heg shape33/node_followup.py "$root" "$later"
```

For retraining in another analysis copy, omit geometry.json, shapeG.json, shapeC.json and screen_shape.json. Use [the earlier paths](../response33/replay.md) for the Response and three matched exports under SERIES33 and the two earlier long exports under LONG33. The metric uses matched batch 3. The two new Response direct batches provide the training forces. Run in order after both build steps.

```bash
run_heg shape33/geometry_test.py
run_heg shape33/train_shape.py
run_heg shape33/screen_shape.py
```

On this four-core host, native training and screening took 131 and 162 seconds, then the two direct batches took 2 h 06 and 2 h 32 including the stopped attempt and deterministic replay. Signed probes and independent derivative follow-up added 211 seconds. Peak observed RSS below 510 MiB. Allow 2 GiB scratch for these new exports, more if regenerating parent banks. Fresh seeds require updating the run and receipts. For fresh experiments run the scale-aware audit on all rows selected by the original influence rule and remove the historical requirement that a specific error recur.
