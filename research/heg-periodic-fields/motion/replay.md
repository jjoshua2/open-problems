# CPU replay for the polarized motion study

Use Bash on Linux, Python 3.10+ with assertions enabled, float64 NumPy and SciPy, g++ with OpenMP, OpenBLAS headers and libraries, and CPU PyTorch for the [oracle](oracle_motion.md). Research only. Read the [plan](plan.md), [extensions](extension.md) and [Flex budget](budget.md) first. All gaps are gas minus crystal in µHa/e at equal final twists 10 and 11.

## Choose the scope

* For a quick check, run only the first block. It rebuilds the [R panel](panel_summary.md) from archived JSON using standard Python if all eight transfer scores are present. This checks reduction and provenance only.
* For the main sampling replay use the frozen models. X and its guides, R and its transfer scores, and Flex are separate sections. Flex needs X. R can run without X except for the last translation analysis. No older Monte Carlo banks are needed.
* Start at the root of a **disposable worktree** containing this revision of `codex/heg-cross-motion`. Export the committed files to fresh scratch. Choose a local or external scratch parent with about 30 GiB free. The measured X sampling and shifts took [19,602 seconds](data/gap128r31X0X1X2X3X4X5.json), R took 43,216 seconds on four low-priority CPU threads. Allow a day or more including guides, Flex and postprocessing. These costs depend on host load.

```bash
set -euo pipefail
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
scratch=$(mktemp -d "${TMPDIR:-/tmp}/motion.XXXXXXXX")
git rev-parse HEAD > "$scratch/revision"
git archive HEAD:research/heg-periodic-fields | tar -x -C "$scratch"
cd "$scratch"
pwd
scores=(motion/data/transfer*R0R1.json)
if (( ${#scores[@]} == 8 )); then
    nice -n 16 python3 motion/panel_summary.py --out reduced
else
    echo "Partial archive. Run R sampling and transfer scoring below for this panel."
fi
```

## Build once in that scratch directory

Keep running sequentially in the same shell. The [environment](env.sh) limits OpenMP to four threads, BLAS to one and virtual memory to 8,500,000 KiB per process. Its `research_cpu` function invokes Python at nice +12. Do not run stages in parallel. The two grid commands build the native day, polar, scalar, density, gram and capped gas kernels including 64. The initial stage rewrites the grid A seeds. It leaves the D models intact.

```bash
test ! -e work
mkdir work
mv motion/data work/archived-motion
mkdir motion/data
cp work/archived-motion/mx*Refit.json work/archived-motion/mx*Transfer.json motion/data/
nice -n 4 bash grid/replay.sh build
nice -n 4 bash grid/replay.sh initial
source motion/env.sh
```

Keep the frozen inputs in `day/data` intact. Some scripts regenerate the associated measurement JSON in this scratch copy. [direct.py](direct.py) requires the exact guide31 G/C Cross bytes, and [transfer_motion.py](transfer_motion.py) checks each grid D, Refit and Transfer against its saved manifests. Do not reserialize frozen models. The default path skips the [guide31 fit](../guide31/handoff.md), the [full grid](../grid/handoff.md) and the [earlier day campaign](../day/handoff.md).

## X at 128/31 and independent kinetic controls

```bash
research_cpu motion/direct.py X0 X1 X2 X3 X4 X5
nice -n 4 bash motion/checks.sh
research_cpu motion/sensitivity.py
research_cpu motion/starpool.py --generate --n 128 --rs 31 X0 X1 X2 X3 X4 X5
```

X2 and X5 use Langevin moves. All others use HMC. Each batch has 12 chains × 8192 positions per phase and twist. [checks.sh](checks.sh) runs the bridge and structure controls, short same-model comparisons, CPU PyTorch point checks and the full signed readout. Without PyTorch use `research_cpu motion/readout.py 128 31 X0 X1 X2 X3 X4 X5 --recompute` instead and disclose skipped checks. Preserve the output statistics before fitting controls.

```bash
research_cpu motion/guidecheck.py 11 12
research_cpu motion/control.py fit
research_cpu motion/guidecheck.py 13 14
research_cpu motion/control.py score
research_cpu motion/crystalguide.py --test
research_cpu motion/crystalguide.py --rep 0 1 --count 8192
research_cpu motion/cmcheck.py
research_cpu motion/cross_report.py guide11_12 crystalGuide0_1
research_cpu motion/cross_report.py guide13_14 crystalGuide0_1
```

The [fluid control](control.md) fits X0–2 and guide 11–12, then scores X3–5 and guide 13–14. Do not refresh the training statistics between fit and score. The gas guide coordinates live under `work/grid`. Both comparisons reuse the same [crystal guides](crystalguide.md). Treat them as correlated. Check kinetic balance, tail partitions and the center-of-mass diagnostic separately.

## R0 and R1 at both sizes, densities 30–33

[panel.py](panel.py) draws both phases and both twists per stage, recomputes the readout and stores errors and weights. Freeze the two forecast files before producing the interior readouts. The bounded estimator is a [sensitivity check](forecast_bound.md) motivated by the 64/30 conventional shift outlier. Preserve both proposals on every cell.

```bash
research_cpu motion/panel.py R0 R1 --cell 64 30 --cell 64 33 --cell 128 30 --cell 128 33
research_cpu motion/forecast.py freeze
research_cpu motion/forecast_bound.py freeze
research_cpu motion/panel.py R0 R1 --cell 64 31 --cell 64 32 --cell 128 31 --cell 128 32
research_cpu motion/forecast.py score
research_cpu motion/forecast_bound.py score
research_cpu motion/residuals.py
research_cpu motion/transfer_motion.py test --stage R0 R1
research_cpu motion/transfer_motion.py test --cell 128 31 --stage R0 R1
research_cpu motion/panel_summary.py
research_cpu motion/mirror.py all
research_cpu motion/refitguide.py --cell 64 31 --rep 21 22 --count 4096
research_cpu motion/mobile.py --cell 64 31 --rep 0 1 --count 4096
research_cpu motion/refitguide.py --cell 128 31 --rep 21 22 --count 4096
research_cpu motion/mobile.py --cell 128 31 --rep 0 1 --count 4096
OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 research_cpu motion/outlier.py mxC64r30R111  # add --no-oracle if Torch is absent
```

The first [transfer test](transfer_motion.md) scores seven targets. The second checks the source. D and Transfer are signed changes on the same Refit draws. Their gains do not have the uncertainty of independent absolute energies. With both R and X available also run `research_cpu motion/projection_transfer.py --panel` then `research_cpu motion/gainlaw.py`.

## Flex at 128/31

The archived `mx{G,C}{flex,amp,half}` models in `day/data` used only X0–2. [node.py](node.py) tests pinned signs. Only Flex receives new A banks. [three.py](three.md) pairs X3 with A0 and X4 with A1 and measures the scalar control on those same mixtures. The half step remains reserved.

```bash
research_cpu motion/node.py
research_cpu motion/panel.py A0 A1 --cell 128 31 --model 'mx{p}flex' --count 2048
research_cpu motion/three.py --test
research_cpu motion/three.py --rep 0 1 --per 1024 --reuse
research_cpu motion/flex_result.py
```

Inspect `threePool*` by repeat and twist, both sets of signs, overlap, weight tails, covariance and block errors. The default 8192 bridge count exceeds the A banks. The command above selects 1024 per chain on each side. The bridge reuses X, so count independent repetitions by disjoint bank pairs. These counts come from the [specified budget](budget.md). Confirm completion from the A manifests and both pooled reports.

## Optional training replay and recovery

To retrain [Flex](flex.md), insert this block **before** node and A in a fresh export after X. The protected solve diagnostics were already put aside with the archived motion outputs.

```bash
mkdir work/archived-flex
mv day/data/mx{G,C}{flex,amp,half}.json work/archived-flex/
nice -n 4 bash motion/attempt.sh
```

To retrain the [matched Fourier step](refit.md), insert this block **before** any R sampling in a fresh export after the build. This adds historical T/U forces and V metrics on every D model. Budget additional hours and about 10 GiB scratch. [refits.sh](refits.sh) fits 128/31 first, creates all transferred increments and the source check, then fits the seven targets. Do not use the new outputs to describe the original frozen runs.

```bash
mkdir -p work/archived-refit/{day,motion} work/guide31
mv day/data/mx*{Refit,Transfer}.json work/archived-refit/day/
mv motion/data/mx*{Refit,Transfer}.json work/archived-refit/motion/
nice -n 16 g++ -O3 -std=c++17 -march=native -shared -fPIC -fopenmp \
  guide31/values.cpp -o work/guide31/values.so
research_cpu grid/campaign.py TU
research_cpu grid/confirm.py V
research_cpu grid/confirm.py V --extra
HEG_REPLAY=1 research_cpu grid/bounded.py TU
research_cpu grid/integrity.py
nice -n 4 bash motion/refits.sh
```

**Resume carefully.** Keep pinned NPZs in `work/day`, bounded shifts in `work/grid`, crystal guide banks in `work/motion` and all matching metadata together. Direct and panel jobs reuse matching files. Re-running a readout can change timing fields and invalidate frozen hashes. Crystal guide manifests require the saved coordinates. Bridge reuse checks input times, script and metadata hashes but misses changes to native libraries. Forecasts, fitted models, transfer scores and the panel reduction reject existing output paths. After interruption inspect the manifests, preserve failed files and select only missing cells or start another fresh export. Never remove live banks to bypass a guard.

This command order was reconstructed from scripts and saved records. It has not been executed end to end. Platform-dependent roundoff can change trajectories. Check both time and start splits, charge motion, signed normalization and kinetic balance before interpreting small differences.

## Later direct repeats and structural measurements

From the same disposable export with completed R0,R1 banks, use the following. The 64/30 follow-up has a separate result so the forecast and original failed estimate stay intact. Repeat 2 for Flex uses X5 and A2, independently of the HMC bridge. Keep the separate three-state summaries.

~~~bash
research_cpu motion/panel.py R2 --cell 64 30
research_cpu motion/mobile.py --cell 64 31 --rep 2 3 --count 4096
for r in 31 30 33 32; do
  for n in 64 128; do
    research_cpu motion/starpool.py --generate --n "$n" --rs "$r" R0 R1
  done
done
research_cpu motion/sizecheck.py
research_cpu motion/panel.py A2 --cell 128 31 --model 'mx{p}flex' --count 2048
research_cpu motion/three.py --rep 2 --per 1024
research_cpu motion/stepcheck.py
~~~

## Additional low-cost checks

From the original export before moving any archived files, check the [covariance reduction](samechains.md) directly with `nice -n 19 python3 -BS motion/samechains.py --check`. This consumes only committed JSON and source files. After a full sampling replay, run `research_cpu motion/samechains.py` without the comparison flag. It requires the guide summaries, the HMC reduction and the third Langevin pair. It writes a new summary and refuses to overwrite one already present.

[Import failure preserved](data/importFailure.txt). A one-line test using `python3 -c 'import three'` from the research root resolved the old top-level bridge.py before motion/bridge.py and tried to load gas.so. The stand-alone script invocation `research_cpu motion/three.py --test` in the Flex recipe searches the intended directory first. The control passed with the corrected import path. The problem occurred before any sampling in the test command.

## Independent Flex confirmation to run next

Use a fresh export of this revision, the frozen day models and the build above. Skip X, R, guides and fitting. These stages are reserved for the next experiment and have **not** been run in this study.

~~~bash
source motion/env.sh
research_cpu motion/panel.py A3 A4 A5 A6 A7 A8 --cell 128 31 --model 'mx{p}flex' --count 8192
~~~

This runs 24 jobs in series, each 12 chains × 8,192 retained draws. A5 and A8 use Langevin, the other four stages HMC. The seed formula in [direct.py](direct.py) assigns 30131100 through 30181111 in the 128/31 cell, with offsets for stage, phase and twist. For the combined file `motion/data/gap128r31A3A4A5A6A7A8.json` require the same sign on each twist, both halves and both kernels and over three chain and block errors on the conventional and bounded gaps, with acceptable weight, kinetic and split diagnostics. Use the individual cards for kernel subsets. Reserve the full sample before inspecting energies. A failed sign or precision test is inconclusive. This design does not establish the bulk phase.

Four low-priority threads, no GPU. Based on X0–5 time and the A2 rate, allow 6–9 hours, about 5 GiB for new position banks plus overhead and build files, and 2 GiB resident as a planning estimate. More load can extend this. Scaling the A0–2 gap error by the square root of the draw ratio predicts .091 µHa/e. That assumes comparable autocorrelation and no new tail problems.
