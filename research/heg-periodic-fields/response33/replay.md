# Reproduce the density response

Work from research/heg-periodic-fields. Use a private, clean research-index checkout. Read its AGENTS.md, reserve the work and run start.sh before a production replay. The two archived jobs used [600f86616](https://github.com/jjoshua2/open-problems/blob/600f86616eea89a2f80d29d32936d3f023766702/research/heg-periodic-fields/response33/launch.sh), the active research-stable bcf4ff03 and upstream 83528b6f. This is a native research comparison on unlisted cells. No submission files are involved.

## Small replay without banks

Use Python 3 with NumPy for the energy tables. Install SciPy as well for the projection and order checks. Use the native dependencies in [dilation33](../dilation33/replay.md) only for new samples or training. Do not use python -O.

```bash
export HEG_CORES=16,18,20,26 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=response33:matched33:dilation33:range12:flex24:motion:guide31:grid:day:follow:release:winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
nice -n19 taskset -c "$HEG_CORES" bash response33/check.sh
```

The first replay checks every chain deletion on the reweighting screen. It then checks the direct parameter, binary and source receipts, disjoint streams, signed denominators, split estimates, 512-cycle errors and stored totals. It rebuilds the direct JSON and compares it with the archive. The second replay checks path allocations from half-chain sums. Sampling, force evaluation and coordinate derivatives require banks.

## New sampling using the published fits

For historical replication use the same native toolchain, Linux host environment and commit. Set TOP to the Git root and INDEX to your personal research-index checkout. Use a new export each time. The index is refreshed at the start of each batch. Use the latest instructions and check for updates at the two-hour mark. Keep a running export fixed.

```bash
export INDEX=/path/to/your-private-index
TOP=$(git rev-parse --show-toplevel)
rev=600f86616eea89a2f80d29d32936d3f023766702
root=$(mktemp -d)
for j in 1 2; do
  sh "$INDEX/start.sh" --check || break
  mkdir "$root/response$j" || break
  git -C "$TOP" archive "$rev:research/heg-periodic-fields" |
    tar -xf - -C "$root/response$j"
  echo "$rev" > "$root/response$j/source.commit"
  (cd "$root/response$j" && ulimit -v 4000000 &&
    nice -n19 taskset -c "$HEG_CORES" /usr/bin/time -v bash response33/launch.sh "$j") \
    > "$root/response$j.log" 2>&1 || break
done
```

Each fresh run rebuilds the kernels, tests symmetry, the full determinant derivative and a second path implementation, and draws four independent jobs. Keep output stems distinct. The compact import expects absent batch directories. For example create a new disposable analysis export at the revision containing this note, recent enough to include replay_response.py, and exclude response33/batch1, batch2, direct.json, tails?.json, project?.json, parts?.json, parts????.json and parts.json **from the export**. Leave the tracked archive unchanged. Set SERIES33 to the root containing the original [three batches](../matched33/README.md) and LONG33 to that containing [the longer two](../long33/replay.md). They use batch1/work/dilation33/ and long1/work/long33/batch1/ respectively. Historical metric inputs reside in work/dilation33/ in the analysis export.

```bash
source flex24/env.sh
export PYTHONPATH=response33:matched33:dilation33:range12:$PYTHONPATH
bash dilation33/run.sh build
bash response33/run.sh build
run_heg response33/replay_response.py 1 --import-from "$root"
run_heg response33/replay_response.py 2 --import-from "$root" --save
for j in 1 2; do run_heg response33/signed_response.py "$root" "$j"; done
run_heg response33/parts.py --base "$root" --save
```

Replaying the diagnostic projection with no metric banks is possible by keeping the archived projectG.json and projectC.json. Measured wall times were 2 h 01 and 2 h 00 on four pinned cores at nice 19, including smoke tests. Combined sampling jobs took 12.95 CPU hours, under 400 MiB peak RSS each. Allow about 1.3 GiB for two job exports plus room for the parent trajectories if needed. Exact stream replay is a check of the existing observations. For new evidence reserve a distinct experiment and use new streams.

## Refit from original data

With those verified training and validation paths and compiled kernels, call `bash response33/run.sh fit` and then `bash response33/run.sh screen` in a separate disposable copy omitting the output cards. The metric source is the initial 128/33 Shared fluid and crystal, distinct from all three matched and both long batches. The programs verify SHA-256, models, metadata, chain IDs, layout and source energies. Confirm the numerical fields before using any regenerated step. Timing changes will alter hashes.

The first local probe lacked the trial arm attribute. It stopped during configuration before sampling. The production revision assigns it explicitly. A later analysis file called report.py shadowed grid/report.py during an import test. It was renamed replay_response.py before running the stencils. A convenience script listed unimplemented standalone names. Its build arm worked for both frozen jobs. The current version lists the actual programs. The compact verifier checks the exact historical script bytes including the prior list.
