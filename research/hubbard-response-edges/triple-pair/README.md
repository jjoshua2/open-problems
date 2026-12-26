# Full research pair for the three-position 6×32 state

Started 26 December 2026. **Third attempt in progress.** The [plan](pair-01/plan.json) fixes both independently drawn seeds before scoring. The initial [256-point comparison](pair-01/logpsi.log) passed. This is the unfiltered signed sum with weights 1, √2, 1 using [the reduced-memory build](../BRIDGE_REPLAY.md). The 6×32 #287 parameters are unchanged. The two full samplers are separate from the [matched energy screens](../BRIDGE.md). No score is credited by this plan.

[Index revision](https://github.com/jjoshua2/open-problems/tree/aae307abb903936f78f6f6c3c0880273dc2b9d73) · [Verifier pins](pins.txt) · [Files and SHA-256](inputs.sha256). The instance fingerprint in the plan uses the verifier's canonical JSON encoding. The input list hashes the original bytes. The plan fingerprints the Python entry point. The file manifest also covers the C++ source it compiles.

In the verifier environment, start in a clean directory with the above three files under lean_three32, the instance as instance32.json and refs32.npz alongside it. For a fresh pair run the command below with INDEX pointing to the fixed index checkout. The runner will pick two new seeds. If a technical error warrants a retry of the original plan, keep the old directory intact and use a new one with `--seeds 2130453138 255995715` and the same pin and inputs. Never select seeds based on their results.

```bash
sha256sum -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_WAIT_POLICY=PASSIVE MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
python "$INDEX/verify.py" --pins
python "$INDEX/verify.py" pair --instance-file instance32.json \
  --state python:lean_three32/host_state.py:build --params lean_three32/state.npz \
  --configs refs32.npz --max-hours 48 --dir pair-01
```

The per-score time limit was raised to 48 hours for a CPU workload that projected well past four. The default burn-in, 131,072 samples minimum per sampler, normal and alternate proposal rules, verifier Hamiltonian and all gates are intact. No custom energy kernel. Per-sampler logs need to be read through completion and the pair needs a passing summary before any energy can be reported as a research pair. Official measurement belongs to QMBL.

## Exact run inputs

[Ready directory](ready/) contains the five files used for this pair. The checkpoint is the original [6×32 state](https://github.com/jjoshua2/open-problems/blob/b8db95040017c7b4c5ddfde45191818cd5e0a240/research/hubbard-response/entry/6x32/state.npz) with the same Git blob. The two source files are the outputs of [pack_windows.py](../pack_windows.py) and [pack_lean.py](../pack_lean.py). There is no fitted amplitude multiplier. The 256 reference rows test the signed three-term sum. This package omits compiled objects.

To reproduce the files in an empty directory, set SOURCE to this folder in the current research checkout. INDEX can point to a different checkout holding the [pinned verifier revision](https://github.com/jjoshua2/open-problems/tree/aae307abb903936f78f6f6c3c0880273dc2b9d73). Follow the [verification protocol](../../../VERIFICATION.md), compare current entry and instance hashes before starting new measurements, and keep each measurement directory separate.

```bash
cp -R "$SOURCE/ready/." .
sha256sum -c "$SOURCE/inputs.sha256"
python "$INDEX/verify.py" --pins | diff -u "$SOURCE/pins.txt" -
```

For a repeat of the original plan keep the explicit seeds below. Do not overwrite a previous attempt or discard failed attempts. The verifier does not resume partially sampled chains from a progress file.

## Retry with the same plan

[Attempt 1](pair-01/first.log) stopped during warm-up on 26 December. The isolated state process disconnected and the scorer reported a broken pipe. [No usable score](pair-01/summary.json). The cause is unresolved. Memory headroom was low with a separate calculation running, so the retry keeps those jobs apart and uses seven OpenMP workers. The failed attempt had no reported draws or energy. We retained its directory and verified all five input hashes before restarting.

The new [plan](pair-02/plan.json) is byte-identical to the first. The [independent amplitude comparison](pair-02/logpsi.log) passed again. The second attempt kept the full score and gate settings. The only changes to the command above are `OMP_NUM_THREADS=7 MALLOC_ARENA_MAX=2`, `--dir pair-02` and explicit `--seeds 2130453138 255995715`.

[A separate response study](../ACTION_DESIGN.md) uses other draws. None of its fitted factors enter either verification attempt.

## Third attempt

[Attempt 2](pair-02/first.log) reported that the isolated state process exited with signal 9 during warm-up. [No usable score](pair-02/summary.json). System-wide available memory was near 1.1 GiB when the failure was observed. This is consistent with memory pressure. The signal alone cannot establish its cause.

We finished the separate matrix checks before starting [attempt 3](pair-03/plan.json) at 17:52 UTC on 26 December. Available memory at launch was about 5.2 GiB. The plan is again byte-identical, all input hashes matched and the [256-point check](pair-03/logpsi.log) passed with maximum log-magnitude discrepancy 1.251 × 10⁻¹² and zero phase discrepancy. We recorded system memory every 30 seconds locally. The command in the same environment and directory was

```bash
sha256sum -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=6 OMP_WAIT_POLICY=PASSIVE MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu MALLOC_ARENA_MAX=2 MALLOC_TRIM_THRESHOLD_=262144 XLA_PYTHON_CLIENT_PREALLOCATE=false
python -u "$INDEX"/verify.py pair --instance-file instance32.json --state python:lean_three32/host_state.py:build --params lean_three32/state.npz --configs refs32.npz --seeds 2130453138 255995715 --max-hours 48 --dir pair-03 2>&1 | tee third.log
```

Both seeds and both complete scorecards must pass the pinned verifier's gates. An isolated amplitude check alone supplies no energy. If this run stops, carry the exact manifest and original seeds to a quiet machine, preserve all attempted directories and use a fresh output directory. Do not pool partial results.

## Progress snapshots

**26 December, 18:58 UTC.** [First log](pair-03/first.log) and [progress](pair-03/first.progress) at the end of block 1. The normal sampler discarded 256 full warm-up sweeps per chain in 53.6 minutes. It then recorded 2,048 of the required 131,072 samples. Its first independent local-energy check passed with maximum difference 1.82 × 10⁻¹². Elapsed scoring time was 3,873 seconds including warm-up. At this early pace the 64 blocks plus warm-up would take roughly 12.6 hours. Later blocks may run at a different rate. The alternate sampler has yet to start. These files are point-in-time snapshots. Neither is a scorecard or a restart checkpoint.

The [fresh paired comparisons](../ENVELOPE_RESULTS.md) used other samples. The candidate in those tests adds a correction that is absent from this run.
