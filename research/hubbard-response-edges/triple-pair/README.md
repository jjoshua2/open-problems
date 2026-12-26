# Full research pair for the three-position 6×32 state

Started 26 December 2026. **In progress.** The [plan](pair-01/plan.json) fixes both independently drawn seeds before scoring. The initial [256-point comparison](pair-01/logpsi.log) passed. This is the unfiltered signed sum with weights 1, √2, 1 using [the reduced-memory build](../BRIDGE_REPLAY.md). The 6×32 #287 parameters are unchanged. The two full samplers are separate from the [matched energy screens](../BRIDGE.md). No score is credited by this plan.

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

## Retry with the same plan

[Attempt 1](pair-01/first.log) stopped during warm-up on 26 December. The isolated state process disconnected and the scorer reported a broken pipe. [No usable score](pair-01/summary.json). The cause is unresolved. Memory headroom was low with a separate calculation running, so the retry keeps those jobs apart and uses seven OpenMP workers. The failed attempt had no reported draws or energy. We retained its directory and verified all five input hashes before restarting.

The new [plan](pair-02/plan.json) is byte-identical to the first. The [independent amplitude comparison](pair-02/logpsi.log) passed again. The live pair keeps the full score and gate settings. The only changes to the command above are `OMP_NUM_THREADS=7 MALLOC_ARENA_MAX=2`, `--dir pair-02` and explicit `--seeds 2130453138 255995715`.

[A separate response study](../ACTION_DESIGN.md) uses other draws. None of its fitted factors enter either verification attempt.
