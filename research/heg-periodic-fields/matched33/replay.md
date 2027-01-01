# Repeat and verify

From research/heg-periodic-fields on codex/heg-dilation33. Python 3 with NumPy for the compact checks. The native [environment](../dilation33/replay.md) and original 33 [build](../dilation33/run.sh) are required only to resample or check the private banks. Set HEG_CORES to four permitted physical cores.

```bash
export HEG_CORES=16,18,20,26
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
nice -n19 taskset -c "$HEG_CORES" bash matched33/verify.sh
```

The [reducer](reduce.py) reconstructs the ratio estimates from sums over 512 cycles in [each export](check.py), verifies sample and runtime identities, compares chain and block errors with the direct cards and checks the two original short summaries. [Split arithmetic](drift.py) recomputes both denominators on every deletion. [Tables](tables.py) preserve the control and production flags. Endpoint probes require the original trajectories. The compact checks verify their hashes and thresholds only.

**Seed audit.** The first cross-archive test rejected two reused integer labels 94400110 and 94400111. The historical Local crystal checks used them as Philox translation seeds. Later short crystal production used those labels for PCG64DXSM motion. They are separate algorithms and the checks contributed no estimates. The revised checker strictly tests each prior stream, requires exactly those two old cross-generator matches and rejects any new reuse of either label, any other input seed or chain identifier. All three batches use distinct inputs. All exports retain rep=0, so identify by batch, phase and twist.

## Historical full replay

Use the original [commands and independent trials](../dilation33/next.md) with source commit 9ee125e026a70e7ae0612a802832164910ef8adf in an isolated launch checkout. Follow the current research-index instructions and reserve first. The launch script reads current instructions for each batch. Each invocation was pinned externally to 16,18,20,26 nice 19, with ulimit -v 4000000. Set base to a freshly created scratch directory. The step below reproduces historical seeds only. An independent new test needs new batch numbers, an updated preregistration and explicit changes to the validation of expected seeds in check.py.

```bash
for j in 1 2 3; do
    nice -n19 taskset -c "$HEG_CORES" /usr/bin/time -v bash dilation33/repeat33.sh run "$base/batch$j" "$j" > "$base/run$j.log" 2>&1 || break
done
```

For a replay of the archive steps, use a fresh analysis directory with the source and original dilation33 cards but without matched33/batch*, points*.json, three.json, kinetics.md and measurements.md. Keep the originals. Checkpoints include timing and content hashes so fresh output hashes can differ. The old short compact cards are supplied. Regenerating just those two cards by running drift.py requires the original work/dilation33/directC1?.npz and absent destination files.

```bash
source flex24/env.sh
export PYTHONPATH=dilation33:range12:$PYTHONPATH
bash dilation33/run.sh build
# Only for a replay with the original short banks
run_heg matched33/endpoints.py "$base" 0
for j in 1 2 3; do
    run_heg matched33/check.py "$j" --import-from "$base"
    run_heg matched33/endpoints.py "$base" "$j"
    sha256sum matched33/points"$j".json matched33/batch"$j"/manifest.sha256 > matched33/b"$j".sha256
done
sha256sum matched33/points0.json >> matched33/b1.sha256
run_heg matched33/reduce.py --save
run_heg matched33/tables.py --save
```

The Linux compiler and native binaries must match the recorded model and source hashes when rescoring old paths. Only the launcher's scorer metadata changed during this study. Batch 3 used the updated start.sh briefing (research 2.11.0). All three batches used byte-identical native binary receipts, with the two numbered driver scripts generated from the same frozen source.
