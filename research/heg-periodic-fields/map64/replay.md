# Reproduce the 64 comparison

Run from research/heg-periodic-fields. Set INDEX to a dedicated research-index checkout. Read the latest instructions and reserve any fresh work. CPU only.

```bash
export HEG_CORES=16,18,20,26
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
export OMP_WAIT_POLICY=PASSIVE CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
nice -n19 taskset -c "$HEG_CORES" bash map64/check.sh
nice -n19 taskset -c "$HEG_CORES" python3 -B map64/diagnostics.py
```

The compact check requires Python and NumPy. It verifies the source, fit and result hashes, unique seeds and chains, replay of the signed ratio estimates from chain sums, direct contrasts from blocks, stencil coverage and the propagated recovery ratios. The compact replay checks the stored derivative results. Recomputing finite differences and alternate fields needs the coordinates.

## All four direct batches

Use the [native build requirements](../dilation33/replay.md), a Git checkout with the source commit, and a fresh path. Run from the final research root.

```bash
scratch=$(mktemp -d)
nice -n19 taskset -c "$HEG_CORES" bash map64/rebuild.sh "$scratch/run"
```

This uses isolated exports of d7d6ed936295aa8c2ea7490f5b8b73afe3e58127, including both frozen fits and the frozen screen, verifies pins at launch and builds libraries in each new tree. Read the update checks and honor any newer instructions. No large earlier bank is needed. The source commit lacks the later analysis reducer so the script supplies it from the final research tree. It uses rerun cards from each new export. The four production launches were run separately, then each archive and cross script were run on the matching source files. The wrapper has been syntax checked. Plan 40–45 min and about 300 MB of coordinate banks per batch plus the source exports. Allow 3–4 h, four CPU threads, 4 GB RAM and 8 GB disk for the sequence. Measured peak RSS below 284000 KiB on individual production and cross jobs. Working set may differ with native toolchain. Each exact seed is a reproduction. Change the stream allocation and checks under a new reservation for independent evidence.

## Optional full fit path

Use [the earlier replay](../dilation33/replay.md) for 64 Local 0,1,2 and Carry 2. These precise banks are required by hash. A different compiler or math library may yield different paths. Use a separate export containing the code through 3de1fb4cc8fd5b4c75c1cd688944c56c4b9488a4, before the fitted output files were committed. With the correct training banks in work/dilation33 and matching source and build hashes, execute

```bash
source flex24/env.sh
export PYTHONPATH=map64:shape33:response33:matched33:dilation33:range12:$PYTHONPATH
bash dilation33/run.sh build
bash response33/run.sh build
bash map64/build.sh
run_heg map64/targetfit.py
run_heg map64/screen64.py
```

The fit took 825 s and 230412 KiB peak, screening 397 s and 207292 KiB peak. Both output files include runtime metadata. Compare numerical results separately from wall time and rebuild filenames and receipts only in disposable research directories. The measurements are for the native polarized triangular cell and have no QMBL score.
