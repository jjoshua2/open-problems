# Reproduction and cost

Use branch `codex/heg-flex-tail`, independent of every submission. These are own-sampling studies on custom triangular cells. Start at the research branch repository root. Bash, Python 3.10+, float64 NumPy and SciPy, GNU time, g++ with OpenMP, the OpenBLAS headers and libraries, tar, and taskset are used. No GPU or PyTorch needed. The worktree stays intact. Set HEG_CORES to four allowed logical CPU IDs on separate physical cores. Inspect with `lscpu -e=CPU,CORE,SOCKET`.

~~~bash
set -euo pipefail
export HEG_CORES=16,18,20,26
export CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE
tmp=$(mktemp -d)
nice -n 19 taskset -c "$HEG_CORES" git archive HEAD:research/heg-periodic-fields | tar -x -C "$tmp"
cd "$tmp"
source flex24/env.sh
~~~

All subsequent commands run from that **same disposable export**. Use a scratch filesystem with 45 GiB or more available for full path generation. This round reused the earlier R and short A paths, and rebuilt the A3–8 and tail campaigns from a clean export of parent c8b932d92262c04d91c1c047c6580482bd360de4. Do not combine cards from different builds. Float64 BLAS, native vectorization, math libraries and PRNG versions can change individual Metropolis decisions.

## Fast audit of the checked-in results

~~~bash
heg_cpu bash flex24/verify.sh
~~~

This uses the archived compact summaries, compiles the two local kernels and recomputes the pooled reports. It checks the model, source and chain identities used by those readers. The large simulation paths are outside Git. An exact reduction match does not test equilibration or regenerate local energies.

## Independent sampling and fits

Run the primary stages first. The fresh stage works without the small stage if only the A3–8 confirmation and long tails are needed. The small stage is needed to replay training and the smoke controls.

~~~bash
heg_cpu bash flex24/run.sh build
heg_cpu bash flex24/run.sh small
heg_cpu bash flex24/replay.sh fresh
heg_cpu bash flex24/replay.sh audit
~~~

The [fresh command](replay.sh) uses exactly 12 × 8,192 draws per phase, twist and stage. HMC discards 1,920. MALA discards 4,096 then saves every seventh step. The [long tail comparison](../motion/tailpair.py) uses disjoint streams starting at 58,000,000, 12 chains and 4,096 warm-up plus 4,096 retained points for each arm and job. For a single trial after build use `run_heg motion/tailpair.py flex128` (or refit64 or refit128). Run all three for the aggregate. [Seed conventions](../motion/direct.py) and per-job JSON give exact settings, including both shift seeds. No reduction depends on the old X trajectories.

~~~bash
for op in train score other actual full repeat; do heg_cpu bash flex24/replay.sh "$op"; done
heg_cpu bash flex24/recheck.sh
heg_cpu bash flex24/run.sh forward
heg_cpu bash flex24/run.sh wide
heg_cpu bash flex24/run.sh first
heg_cpu bash flex24/run.sh second
~~~

For the additional density sweeps and the direct check at 32 use

~~~bash
# Skip rpaths only if the corresponding R paths and their original cards are available.
heg_cpu bash flex24/run.sh rpaths
heg_cpu bash flex24/run.sh carry
heg_cpu bash flex24/run.sh widegrid
heg_cpu bash flex24/run.sh first32
heg_cpu bash flex24/run.sh second32
~~~

The 32 sampler can run without rpaths if the original `motion/data/stats_mx*128r32R*.json` cards remain. The trajectory writers resume complete matching jobs. The parameter and summary writers generally create new files exclusively. After an interruption, use the unfinished subcommand from [run.sh](run.sh) or [replay.sh](replay.sh). Avoid rerunning the build over an active export or editing any launcher in use. Use a fresh export for modified scripts. Commit only compact data, code and documentation.

## Cost on the shared machine

The runs used one numerical process at a time, four physical cores, nice +19, passive OpenMP, BLAS single-threaded, and a 4,000,000 KiB virtual-address ceiling. Actual usage was much smaller. Timings depend on other users and disk pressure. The figures below include sampling and scoring where applicable. They exclude waiting for other work.

| Task | Four-core elapsed | Peak process RSS |
|---|---:|---:|
| A3–8 fresh confirmation | 5 h 40 min | 561 MiB |
| Refit64, Refit128, Flex128 long pairs | 42, 118, 120 min | 281 MiB or less |
| Extra mixture and surface study | 2 min 26 s | 207 MiB |
| Small fits + held-out scores | 8 min | 535 MiB |
| Transfer to 48 independent tail paths | 5–6 min per pass | 284 MiB |
| Full trajectories, all four repetitions | 2 h 32 min | 281 MiB |
| Forward and translation diagnosis | 59 min | 567 MiB |
| Full eight-cell transfer scoring | 21 min | 564 MiB |
| Wide training + scoring | 16 min | 573 MiB |
| First Wide sampling triplet | 1 h 53 min | 266 MiB |
| Wide grid including order | 39 min | 406 MiB |

For capacity planning allow 2–3 h per new triplet of direct/guide/MALA panels, about 1.3 GiB disk each. New R path generation is a separate multi-hour job. It covers 68 independent jobs, about 6.68 million saved configurations. Allow 12–22 hours on a shared CPU. Check [motion/replay.md](../motion/replay.md) if earlier model training is required. The full pipeline is assembled from the executed stages. It was not rerun as a single recursive campaign.
