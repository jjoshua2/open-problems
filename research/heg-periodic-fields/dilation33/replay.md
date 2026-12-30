# Repeat the 33 comparison

First load the current research-index instructions in a dedicated checkout. Reserve any new calculations. The research branch is codex/heg-dilation33. Use Python 3 with NumPy and SciPy, GCC with OpenMP, OpenBLAS development libraries, GNU time and taskset. All commands start in research/heg-periodic-fields. The active mask here was 16,18,20,26, four distinct physical cores. Set HEG_CORES to your permitted CPUs. The shell runs at nice 19, BLAS single threaded, OMP passive, GNU time and a 4000000 KiB virtual address limit for the native study. No CUDA.

## Compact controls

```bash
export HEG_CORES=16,18,20,26
bash dilation33/replay.sh check
```

This takes seconds and requires no coordinate banks. It checks the signed finite-group quadrature and rederives direct energies, contrast errors, leave-one-out ranges and all stored panels from compact records, including the comparison to the prior fixed-state prediction. The [cards](data/) also preserve source, sampler, binary and model hashes. Diagnostics such as the autocorrelation estimates require full trajectories to regenerate them from scratch.

## Regenerate in a fresh disposable export

Do not overwrite the archived results. Keep any prior 32 files separate. From the research root of a Git checkout, export the tracked tree and move only the exported data aside.

```bash
dest=$(mktemp -d)
git -C ../.. archive HEAD:research/heg-periodic-fields | tar xf - -C "$dest"
cd "$dest"
mv dilation33/data dilation33/archived
export HEG_CORES=16,18,20,26
bash dilation33/replay.sh measure
```

For the optional two-law stage, pass the absolute path containing the eight original `target{64,128}{G,C}1{0,1}.npz` as the argument after measure. The bank hashes must match the [32 cards](../range12/data/target64G10.json). These arrays came from the [Selected sampler](../range12/target.py) at 1a26700e747bbc707bdff8e79637bb98cb3f6103. They are not in Git. For the original generator follow [the 32 replay](../range12/replay.md) on a separate export, especially the two target stages. A different build or numerical library can change the chain or NPZ hash. Do not relabel new draws as a replay of the old banks. Without these banks the 33 energy and structure comparison still runs. The optional section of study.json is then absent.

In this study the three Local batches ran in order 0,2,1. The 32 bridge used just Carry 0 and the original donors and ran before Local 1. The script puts that read-only replay last. The equal-source diagnostic uses the saved 0 and 2 paths. Each stage has its own seeds, so neither reorder changes a chain. For an independent repetition, keep the four fit files and the ten compiled libraries, choose unused repetition IDs and start with the targeted commands below. For the deployed code, 3 and 4 are guided, 5 is ordinary. Set aside about 4.5 hours and 2 GB of disk on four cores.

```bash
for i in 3 4 5; do
    bash dilation33/run.sh sample local "$i" 64 128 --production
    bash dilation33/run.sh tails local "$i"
    bash dilation33/run.sh structure "$i"
done
bash dilation33/run.sh report --local 3 4 5 --order 3 4 5 --write --output dilation33/data/repeat345.json
```

Use a distinct output name when reducing new repetitions. Do not overwrite study.json or pool different fits. Keep both twists and both sampling laws. The start and time diagnostics, ordinary kinetic tails, raw gain and price check need to agree before using a narrow energy error.
