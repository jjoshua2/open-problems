---
item: X-verifier-guided-spin-resume
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: bef0813e4e1f73788d459264023c2366f70e058c
system: verifier infrastructure, guided spin burn, hybrid PT production and passive spin diagnostics
method: Continue guided spin scores and traces after interruption on top of verifier PR 22, check shared lattice behavior
prior: X-verifier-lattice-resume, X-verifier-lattice-defaults, X-spin-634-hybrid-v2-pair, X-spin-634-physical-refresh
baseline: jjoshua2/verifier PR 22 at 46569e62aedf93f27d61f9889e8ab08510591fc2, stable 2.9.1 cannot restore #634
control: The same inputs and seed with and without interruption on both samplers. Compare raw arrays and trace bytes before using any summary.
comparison: Square 196 reproduced all 4096 replicas at sweep 5 after a save at sweep 4. No retained draws, energy comparison or speedup estimate.
retry: Run a full pair on a durable machine after the dependencies land and the new pin and restart path have been tested together. Check for a later original result first.
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier 1e4bb7c240dfe941da68262a8ce0261f55fb8a03 and 72e20f5503ad608e624eb5751b81bc895095b77a
artifacts: audit/guided-spin-resume and jjoshua2/verifier tests/test_spin_resume.py
branch: research-guided-spin-resume-20261229
commit: 72e20f5503ad608e624eb5751b81bc895095b77a
pr: https://github.com/jjoshua2/verifier/pull/27
---

## Resume the sampler and its independent checks together

[PR 27](https://github.com/jjoshua2/verifier/pull/27) adds the missing guided and hybrid spin support to
[PR 22](https://github.com/jjoshua2/verifier/pull/22). When [PR 26](https://github.com/jjoshua2/verifier/pull/26)
introduced passive reports by default, the branches overlapped. The [combined revision](https://github.com/jjoshua2/verifier/commit/72e20f5503ad608e624eb5751b81bc895095b77a)
keeps its estimator fallback choices and timing history. These changes remain outside the research pin.

The [unresolved v2 attempt](2026-12-29-X-spin-634-hybrid-v2-pair-Codex.md) on 2.9.1
has no restorable sampler state. This test used a separate copy of the inputs and the
[guide benchmark](2026-12-29-X-spin-634-burn-kernel-Codex.md) seed, 96341863. It did not launch another pair.

### Evidence in order

| Check | What happened |
|---|---|
| [First revision](https://github.com/jjoshua2/verifier/commit/1e4bb7c240dfe941da68262a8ce0261f55fb8a03) with 4×4 J1–J2, seed 7, four chains, 16 replicas on the first sampler | 8 guided and 16 ordinary sweeps. Stopped after sweeps 4, 8, 24 and production blocks 1 and 3 of 4. Both samplers reproduced all 64 draws’ energy and log-magnitude arrays, acceptance, repeat and local checks, work counters, stopping decisions and trace hashes. Replaying the last block after trace publication also agreed. |
| Fresh interpreter, same 4×4 fixture, JAX state | Killed by an explicit process exit after one block. The first test expected the loop label `target` on a CLI card that correctly said `budget`. Corrected that test assertion. Separate starts rejected a changed seed and `--plain`. The valid restart recompiled the guide and reproduced the control card except wall time, report path and restart metadata. The 64-sample screen remained unqualified. |
| [Synthetic I/O](../audit/guided-spin-resume/io.json), first revision | Ten warm local writes per shape, 65,536 sample series, CPU arrays, 256 KiB dummy report. Median write including checksum, flush and fsync 35.9 ms for 256 × 16 replicas, 27.9 ms for 1,024 independent chains. Approximate sizes 3.68 and 4.14 MB. Excludes device transfer and reevaluation. |
| [Square 196, first revision](../audit/guided-spin-resume/replay.json) | Full 256 × 16 replicas, 196 spins. On sweep 4 all guide counters also matched the earlier benchmark, including 231 dense replays. A 955,306-byte sampler checkpoint took 22.6 ms to save and 14.03 s to reload including compilation and amplitude checks. The separate state process was reopened. Sweep 5 reproduced the uninterrupted sampler leaves, weights, ladder, movement counters, both guide random streams and guide report. 4,014,080 inner attempts, 287 dense replays, largest checked error 9.87e−9 and zero repeat error. |
| [Square 196, combined revision](../audit/guided-spin-resume/replay-defaults.json) | Repeated the same drill after integrating #26. The hashes at both boundaries, guide reports, compiled engine and restart positions matched the first revision. Saving the same 955,306-byte sampler checkpoint took 26.9 ms, reloading took 26.25 s. Different machine load makes the two timings unsuitable as a speed comparison. |
| Shared archive and automatic choices | The original #22 control selection passed 13 tests. The first revision passed 138 distinct tests, the combined revision 145. One optional full-budget Hubbard pair was skipped on each revision. Both Hubbard and t-J samplers reproduced their raw series and checks across burn and production stops on reduced fixtures (seed 7, 4 chains, 8 burn sweeps and 64 draws). Both spin defaults matched ordinary calculations, including the deliberate fallback tests. A changed guide, compiled engine, report owner, trace or damaged archive was refused. |

Timings are single observations on a shared Xeon Platinum 8573C, with JAX x64, Python 3.12.16,
NetKet 3.23.0 and JAX 0.8.3. The square-196 checkpoint here exercises the burn state only.
It is smaller than a full production archive. No change to the physical model, sample budget,
burn length or error thresholds. No production mixing conclusion follows from a single replayed sweep.

### Reproduce

Use the [test source](https://github.com/jjoshua2/verifier/blob/72e20f5503ad608e624eb5751b81bc895095b77a/tests/test_spin_resume.py)
and [test results](../audit/guided-spin-resume/checks.json). From the corresponding verifier checkout
set `AUDIT` to the absolute path of [this audit](../audit/guided-spin-resume)
and `ENTRY` to a separate frozen #634 input directory. The JSON records include all input hashes.
Do not run the replay inside a measurement directory.

```sh
export PYTHONPATH="$PWD" JAX_ENABLE_X64=true OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE NUMEXPR_NUM_THREADS=1
python -m pytest -q tests/test_spin_resume.py
python "$AUDIT/io_cost.py"
OMP_NUM_THREADS=4 python "$AUDIT/replay_634.py" "$ENTRY"
```

**Decision.** Review as a recovery feature. Use an identical frozen command and machine.
A checksum catches accidental archive damage. It provides no authentication. Time forecasts can
differ after a stop. A state with hidden history can drift, and a time limit can change the last
block. Keep all existing statistical and trace checks, and continue treating early stops and
custom starts as screens.
