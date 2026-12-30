# Replaying the square calculation

For each new assignment or handoff, set `INDEX` to your private persistent research-index checkout. Use [the index instructions](https://github.com/jjoshua2/open-problems/blob/research-index/README.md#working-on-something). With Git 2.34 use `git sparse-checkout init --cone` before setting the directories so the root policy files are included. At the research root run

```bash
nice -n 19 taskset -c 16 bash physics-start.sh
```

The launcher runs the current `start.sh`, prints AGENTS.md, checks the pins and prints a new `HEG_FROZEN_INDEX` path. Read the briefing and check ownership before spending compute. Give workers the current SWARM.md prompt and their own checkout. Keep the displayed index commit in the claim and log. In each verifier subshell use `export INDEX="$HEG_FROZEN_INDEX"` with that path, retaining the private checkout for claims and logs. Never refresh any checkout serving an active pair. Keep the original snapshot, settings and calls for resumes. If the live pin has changed, distinguish historical replays from fresh work. The scripts below run individual stages inside an assignment. They never pull.

Start in `research/heg-periodic-fields` in a **disposable worktree** on codex/heg-window21. Fetch [the rounds source](https://github.com/jjoshua2/open-problems/tree/feb32fbdaeeee386b8d81034cb35e77aefdba446/qmbl-gas-rounds) if its objects are absent. Initialization is from the [21/5 liquid entry](https://github.com/quantum-many-body-leaderboard/open-problems/pull/447). The code, including Claude's original rounds model, and our newly trained parameters are distributed under the repository's Apache 2.0 license. The frozen instances come from QMBL. No large banks or recursive replay are required.

Stored bank cards require matching scratch files, so put the reference results aside. Keep the two frozen checkpoints for direct replication. Retraining on a different platform may follow a different stochastic trajectory.

```bash
export HEG_CORES=16,18,20,26  # adapt to four allocated physical cores
mkdir -p work/window21/archive
mv window21/data work/window21/archive/
mkdir window21/data
cp work/window21/archive/data/{instance*.json,carry.npz,rounds.npz} window21/data/
nice -n 19 taskset -c "$HEG_CORES" bash window21/bootstrap.sh prepare
cmp work/window21/source.sha256 work/window21/archive/data/source.sha256
# Optional training, about five minutes. Omit the .npz copies above if refitting.
# nice -n 19 taskset -c "$HEG_CORES" bash window21/bootstrap.sh train
(
    source flex24/env.sh
    export PYTHONPATH=range12:$PYTHONPATH
    if test -f work/window21/P/train.npz; then run_heg window21/base21.py freeze; fi
    mkdir -p work/range12
    heg_cpu g++ -O3 -march=native -fopenmp -std=c++17 -fPIC -shared range12/two.cpp -o work/range12/two.so
    run_heg window21/base21.py pilot
    run_heg window21/control.py
    run_heg window21/base21.py fit
    run_heg window21/base21.py carry
    run_heg window21/fit21.py
    run_heg window21/base21.py test
    run_heg window21/angscore.py
)
```

The first interactive `python -c` angular check kept an empty path entry and imported a different `bridge.py`, failing to find its unrelated `gas.so`. File-based commands load `motion/bridge.py`. Do not add the research root ahead of the listed modules. The square control passed with the script directory first.

## Independent checks

Use a fresh shell outside the native virtual memory limit. Set `INDEX` to an absolute checkout of research-index at cd470449463f3850dd8a440c70eca9af83d353f5. Set `VPY` to an absolute CPU-only Python 3.13 in a venv with its `verifier/requirements.txt`. The wrapper requires Linux, pins the job with nice 19 and polls total session RSS every 75 ms. Its 8.3 GB trip point leaves headroom but cannot enforce a kernel memory limit. Run jobs sequentially. The point check reads the original JAX source directly. The other commands use the unmodified bundled research scorer with process isolation. A probe is never an energy measurement.

```bash
export HEG_REPLAY_REV=9d3ac1701450cee06016a8e7cb9c863ca7537dc0
bash window21/verify.sh rounds point 1
bash window21/verify.sh rounds probe 9122901
bash window21/verify.sh rounds screen 9122902
```

The first point check used a shared JAX venv, with devices hidden and the CPU backend asserted. An installed CUDA plugin reported a failed discovery attempt. Subsequent JAX jobs use a separate CPU venv excluding that plugin. `window21/data/roundsref.npz` contains independent signs, log amplitudes and gradients at 19 points. Positions and derivatives use bohr conventions. Kinetic energies are in µHa per electron. The square structure checks in `physical.py` use reciprocal vectors of this box. The generic `motion` counters only check movement.

The probe passed. [The short score](data/roundsscreen.json) **failed** split R-hat at 4,096 samples, with 32 draws per chain. All nine physics gates passed. The JAX export used a symbolic batch and an isolated child. This screen used the existing environment's NetKet 3.22.4 and Numba 0.68.1. HEG proposals run in the continuum code. For full research measurements use the pinned environment (including NetKet 3.23.0 and Numba 0.67.0). The file SHA-256 of the instance and the scorer's canonical sorted-JSON fingerprint are different conventions.

The full [research pair](data/pairrounds/summary.json) qualified at **−32062.296 ± .146 µHa/e**. Its [first measurement](data/pairrounds/first.json) was −32062.282 ± .191 and [second](data/pairrounds/second.json) −32062.315 ± .225. Both flagged tails. The second also flagged R-hat at 1.01035. The sampler agreement statistic was .114. Each sampler used 128 chains with 512 retained draws per chain. The kinetic estimators differed by .303 and 1.331 standard errors. Neither burn reached the adaptive cap. All nine physics gates passed on each. The log-amplitude discrepancy from native reference inputs was below 6.3e−11 with matching phases. See the [resource and log record](data/pairrounds/audit.json). The pair took 69.4 minutes, 3.37 core-hours, peak session RSS 1.94 GB, including a brief overlap at startup with an identical-state bridge control inside the same four-CPU affinity mask. Only QMBL can report official measurements.

```bash
export HEG_REPLAY_REV=9d3ac1701450cee06016a8e7cb9c863ca7537dc0
JOBS=3 HOURS=5 bash window21/verify.sh rounds pair 9122903 9122904
python3 window21/receipt.py rounds 9122903 9122904
```

To confirm the selected angular change, in the native subshell above run

```bash
run_heg window21/base21.py extra
run_heg window21/checkmix21.py
```

The initial filename `confirm.py` shadowed the unrelated Langevin provider used by the legacy importer. That first invocation failed before sampling. The fix uses a unique name.

For the spectral diagnostic, in the native subshell with the same INDEX run

```bash
run_heg window21/triples.py fit "$INDEX"
run_heg window21/triples.py test
```

### Refit and stability series

Use the outer shell with INDEX and VPY set and HEG_CORES exported. The launcher uses native subshells and starts JAX separately for each check.

```bash
nice -n 19 taskset -c "$HEG_CORES" bash window21/refits.sh refit star fine together
(
 source flex24/env.sh
 export PYTHONPATH=range12:$PYTHONPATH
 for k in star fine together; do
   for r in 0 1; do
     run_heg window21/bridge21.py refit "$k" "refitdraw$r" "${k}draw$r" "refit${k}br$r"
   done
 done
 run_heg window21/tail21.py near rounds refit star fine together
)
```

The first refit was launched with extend.py as of c565c1f64. Its nested OpenMP child initially inherited the main thread's first CPU. Affinity was restored during burn-in and the checked-in launcher explicitly supplies the four CPU IDs to each nested run. Only timing is comparable across machine builds. See the [refit note](density.md) for the failed numerical thresholds and recovery. The step counts, initial walkers and seeds are in each training receipt.

### Matched comparison with the open submission

Reproduce the current #38 checkpoint with [pair38.sh](pair38.sh) using the same research scorer, worker count, chunk, diagnostics, budgets and two proposal types. This uses the seeds of the historical upstream allocation failure, as recommended for memory retries. Each checkpoint has distinct seeds. The script extracts the two #38 files by commit and verifies all three SHA-256 hashes against the archived index row, including the instance. It writes only into local scratch.

```bash
nice -n 19 taskset -c "$HEG_CORES" bash window21/pair38.sh pair
python3 window21/receipt.py pr38
```

[The control](data/pair38/summary.json) qualified at −32047.635 ± .553 µHa/e. Sampler one gave −32047.476 ± .765 with R-hat and thermalization warnings. Sampler two gave −32047.809 ± .801, with an R-hat warning. Both had no HEG advisories. This resolves the earlier lack of a matched research pair for that checkpoint. The upstream allocation failure remains open. Resource log [here](data/pair38/audit.json). The combined difference in favor of the new 21/30 rounds parent is **14.661 ± .572 µHa/e**, with independent variances added. The prior V-135 native comparison and the baseline quoted on #38 are different evidence.

For the symmetric and signed comparison, in a fresh native subshell with PYTHONPATH and HEG_CORES as above

```bash
run_heg window21/angle21.py
for k in refit star; do
    for r in 0 1; do
        run_heg window21/angle21.py rounds "$k" "parent$((6-r))" "${k}draw$r" "rounds${k}br$r"
    done
done
for k in star fine together; do
    for r in 0 1; do
        run_heg window21/angle21.py refit "$k" "refitdraw$r" "${k}draw$r" "refit${k}br$r"
    done
done
```

For the constrained study, in a new shell with INDEX and VPY exported and the same four-core affinity, use

```bash
bash window21/refits.sh restrained annular regular
source flex24/env.sh
export HEG_CORES PYTHONPATH=range12:$PYTHONPATH
run_heg window21/tail21.py nearTied star restrained annular regular
for k in restrained annular regular; do
  for r in 0 1; do run_heg window21/angle21.py star "$k" "stardraw$r" "${k}draw$r" "star${k}br$r"; done
done
```

For the frozen confirmation use the native subshell for the first block, then the outer shell for the second.

```bash
export HEG_CORES
run_heg window21/extend.py test rounds refit star regular --reps 2 3
for r in 2 3; do
    run_heg window21/angle21.py rounds star "roundsdraw$r" "stardraw$r" "longStar$r"
    run_heg window21/angle21.py refit star "refitdraw$r" "stardraw$r" "longControl$r"
    run_heg window21/angle21.py star regular "stardraw$r" "regulardraw$r" "longRegular$r"
    run_heg window21/angle21.py rounds regular "roundsdraw$r" "regulardraw$r" "longAll$r"
done
```

```bash
# Keep star2's failed independent kinetic test. It stopped before sampling.
bash window21/refits.sh star2 || test -s window21/data/star2signed.json
bash window21/refits.sh refit2 regular2 restrained2
source flex24/env.sh
export HEG_CORES PYTHONPATH=range12:$PYTHONPATH
for r in 0 1; do
    run_heg window21/angle21.py restrained2 regular2 "restrained2draw$r" "regular2draw$r" "repShort$r"
done
```

Recompute the signed differences, tail fractions and closure tests from compact cards only. The reducer checks any existing digest in place.

```bash
python3 -B window21/reduce21.py screen confirm repeat
```

Use a fresh shell for the rank-one checks, with the original four-CPU mask, nice 19 and pinned CPU VPY as above. The first command for star2 fails on the original local kinetic tolerance. Preserve the result.

```bash
export JAX_ENABLE_X64=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
unset OMP_PLACES OMP_PROC_BIND PYTHONPATH
python3 -B window21/guard.py work/window21/anchorStar2.resources "$VPY" -B -u window21/pole21.py work/window21/rounds/state.py star2 || test -s window21/data/star2pole.json
for k in regular regular2 star; do
  python3 -B window21/guard.py "work/window21/anchor_$k.resources" "$VPY" -B -u window21/pole21.py work/window21/rounds/state.py "$k"
done
export HEG_REPLAY_REV=9d3ac1701450cee06016a8e7cb9c863ca7537dc0
JOBS=3 HOURS=5 bash window21/verify.sh regular pair 9122911 9122912
python3 -B window21/receipt.py regular 9122911 9122912
python3 -B window21/direct_tails.py
```

### Four-shell finalist

All four research pairs used 2.6.2. For a historical replay, use the index at 9216bc0e93ee7da7cfcac6349ef3b89fa84c3ba2 for that snapshot of the scorer. Set the following in the historical shell before using verify.sh.

```bash
export HEG_REPLAY_REV=9d3ac1701450cee06016a8e7cb9c863ca7537dc0
JOBS=3 HOURS=5 bash window21/verify.sh star pair 9122931 9122932
python3 -B window21/receipt.py star 9122931 9122932
```

The [research pair](data/pairstar/summary.json) passed at −32062.568 ± .132 µHa/e. Both samplers flagged tails, Hill 2.84 and 2.71. The second log-amplitude R-hat was 1.01213. No unreliable error flag, nonfinite field, capped burn or HEG advisory. The kinetic consistency statistics were 1.60 and 1.78. Each measurement evaluated 65,536 local energies with the packaged JAX state and checked 256 independently. Wall times for sampling including warm-up were 2,523 and 2,241 s. Total time through closing checks and launcher was 5,002 s, with 3.88 CPU core hours and 2.02 GB peak. For the upstream pair, removing three-worker parallelism could raise the first time to about 2.1 hours and the second to about 1.2 hours including 1,237 s of second burn. Allow 5 hours per measurement. Those times are projections.

Before the submission rehearsal, the live index 998336d6c36823d5fca850a39671bd90a0f77fbc upgraded its launcher to 2.9.1 and retained the same upstream pin. Use the CPU-only upstream venv with dependencies pinned by upstream requirements. Refresh only in your dedicated checkout and pass a private export into the job. Use the new launcher in a separate shell, outside the native ulimit. For a score-only replay with no training, use the initialization through bootstrap prepare above and copy the two files star.npz and starref.npz from the archive to window21/data/. Skip this copy if you already generated them.

```bash
export HEG_REPLAY_REV=0cc96966e85493fce7f28d19c43e365bd15eec0d
HOURS=5 CHUNK=2 bash window21/verify.sh star upstream 9122941 9122942
python3 -B window21/receipt.py --upstream star 9122941 9122942
```

## New runs after the 2.10.0 release

Use the current start.sh and private export for each new assignment. The [index update](https://github.com/jjoshua2/open-problems/blob/a50e6b55a332f838e7aafaaa5e399feb34f27368/VERIFICATION.md#what-changed-in-2100) landed **during** the starFine pair. That pair used its unchanged c33ce403 export. Keep `HEG_REPLAY_REV` confined to historical replays, including when resuming the old research scripts. No running checkout was updated.

At 248067cfa4da20afa2d92c50c1670c1254aa2b9b, `verify.sh` now requests `--plain` and omits `--heg-workers` for new scores and pairs. The packaged evaluator runs on one worker. The previous three-worker protocol and previous pin are compatible only with the replay switch. The upstream pair still uses its original pin. The wrapper checks pins and stops for an unknown revision. The dry runs checked argument selection for all three command paths and the archival reader was retested on full historical research and upstream cards. The new plain protocol has not been timed on starFine.

A fresh independent check for the owner of the next claim can use the following from a clean copy. Allocate four physical cores at nice 19, CPU JAX, 10 GB memory and a clean scratch directory. Allow 5 hours per sampler, including the crowded-start checks. The previous upstream pair took 2.87 hours total on a slightly smaller state. A 3–5 hour total is a planning estimate. For an upstream rehearsal use a CPU Python environment with the unmodified upstream requirements and a separate output directory.

```bash
# Start here from the research root of a fresh, unmodified worktree.
# Set HEG_FROZEN_INDEX from physics-start.sh, VPY and UPY to absolute CPU Python paths.
set -euo pipefail
: "${HEG_FROZEN_INDEX:?}" "${VPY:?}"
export INDEX="$HEG_FROZEN_INDEX" VPY
nice -n 19 taskset -c 16 bash window21/bootstrap.sh prepare
cmp window21/data/source.sha256 work/window21/source.sha256
sha256sum -c <(grep -E 'instance30.json|starFine(ref)?.npz|rounds/state.py' window21/data/pairstarFine/input.sha256)
unset HEG_REPLAY_REV
HEG_SHOW_COMMAND=1 bash window21/verify.sh starFine pair 9122961 9122962
HOURS=5 CHUNK=2 bash window21/verify.sh starFine pair 9122961 9122962
python3 -B window21/receipt.py --plain starFine 9122961 9122962
VPY="${UPY:?}" HOURS=5 CHUNK=2 bash window21/verify.sh starFine upstream 9122963 9122964
python3 -B window21/receipt.py --upstream starFine 9122963 9122964
```

The new standard run must have mode research, a verified entry, both physical and numerical checks and both crowded-start verdicts. Inspect any fallback, warning, nonfinite fields and unreliable uncertainties. A passing accelerated verdict alone cannot supply this evidence. Do not push to an existing entry as a result of these checks.
