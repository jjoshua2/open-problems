# Replay twist 11 at 128 and radius 33

From research/heg-periodic-fields on codex/heg-dilation33, use Python 3 and NumPy for the compact checks. This is a custom triangular cell. No QMBL score.

```bash
export HEG_CORES=16,18,20,26
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 OMP_WAIT_POLICY=PASSIVE PYTHONDONTWRITEBYTECODE=1
nice -n19 taskset -c "$HEG_CORES" bash quarter33/check.sh
```

Verify hashes, independence, restored parameters, signed chain and block errors, contributions and saved finite-difference coverage. Absolute estimates use the native local energy. The compact archive includes 512-step block sums per chain. Each 5-vector in summary2.json gives estimate, chain SE, block SE and extrema over independent chain deletions. For start contrasts each deletion affects only its own start stratum. Report paired gains separately from direct means.

## Fresh exports for the recorded seeds

For a new run read the latest instructions, reserve the work and export INDEX to the dedicated index checkout. First check [the native dependencies](../dilation33/replay.md). Separate exports protect the running jobs.

```bash
set -euo pipefail
top=$(git rev-parse --show-toplevel)
base=$(mktemp -d)
pin=0beddc78b113e64b01ec34439e5965db386f5c62
for j in 1 2; do
    sh "$INDEX/start.sh" --check
    dir="$base/quarter$j"
    mkdir "$dir"
    git -C "$top" archive "$pin:research/heg-periodic-fields" | tar -xf - -C "$dir"
    echo "$pin" > "$dir/source.commit"
    (cd "$dir" && ulimit -v 4000000 &&
      nice -n19 taskset -c "$HEG_CORES" /usr/bin/time -v bash quarter33/launch.sh "$j") \
      > "$dir.log" 2>&1
done
```

A repeat of these seeds checks reproducibility only. For genuinely independent data, assign unused launch and translation seeds, update the validator and predeclare the new protocol on a research branch. Native toolchain changes can change paths and hashes.

## Import and full stencils

Use a separate analysis copy with no prior C11 output files. The analysis requires the same generated Python modules and native libraries. The commands below leave all running and historical files untouched.

```bash
mkdir "$base/analysis"
git -C "$top" archive 811b047dc48c8fa0ddc33a906713cab0f661102e:research/heg-periodic-fields | tar -xf - -C "$base/analysis"
cd "$base/analysis"
source flex24/env.sh
export PYTHONPATH=work/pulse33/src:quarter33:pulse33:shape33:response33:matched33:dilation33:range12:$PYTHONPATH
bash dilation33/run.sh build
bash response33/run.sh build
run_heg pulse33/prepare_strong.py
for j in 1 2; do
    run_heg quarter33/audit11.py "$j" --archive "$base" --write
    run_heg quarter33/fd.py "$base" "$j"
done
```

The optional additive decomposition consumes C11 banks from both earlier [Shape](../shape33/replay.md) runs under "$base/shape1" and "$base/shape2" and the stronger [five-leap run](../pulse33/README.md) under "$base/strong". It checks every bank hash against the original card and matches the block sums. With all five exports run `run_heg quarter33/groups.py 2 --root "$base"`. Without the old coordinates use the compact check on the final checkout to replay from the saved sums.

For the later group sensitivity, time controls and directional tests, copy centers.py, weak.py, trends.py and axis_check.py into quarter33/ in the separate analysis export from the final checkout. After writing parts2.json run

```bash
run_heg quarter33/centers.py --write
run_heg quarter33/weak.py --root "$base"
run_heg quarter33/axis_check.py "$base"
run_heg quarter33/trends.py --write
```

Use the recorded cards in the final checkout for the compact replay. The signed projection is sensitive to toolchain and source identity. Allow about 95 minutes for both production launches on the stated four cores, plus 5–10 minutes for checking all five banks if available. Only the older archives require reproducing earlier jobs. Allow roughly 210 MB per new trajectory plus the source exports, binaries and analysis. The two direct runs and their stencils can be reproduced without the three old coordinate banks.
