---
item: X-verifier-fast-resume-integration
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-29
index_commit: 4e58bb509dca9e9e0fd2c754aff8975fc6906056
system: Verifier infrastructure, lattice checkpoint integration with the optimized 196-spin guide
method: Integrate PRs 19, 22, 26, 27 and check the bundle and pair launcher
prior: X-verifier-lattice-resume, X-verifier-lattice-defaults, X-verifier-guided-spin-resume, X-spin-634-burn-kernel
baseline: 2.9.1 at 0cc96966e85493fce7f28d19c43e365bd15eec0d and the recorded PR 27 all-replica replay
control: Previous FP64 guide with identical inputs, fixed paths and RNG, restored versus uninterrupted trajectories, plus the published PR 27 sweep hashes
comparison: Median CPU time fell 10.89% on mixed guide batches. All 816144 decision events matched. Saved and uninterrupted trajectories agreed. No full score.
retry: Repeat timings on another CPU and later blocks. Rerun the two expensive RBM fixtures unchanged on a faster host. Stop on any trajectory, fallback, integrity or gate mismatch.
outcome: helped
evidence: diagnostic
evaluator: jjoshua2/verifier research-stable c33ce403b20e71c6776f03eab727efa4cd9f1f0a
artifacts: audit/fast-resume and the verifier fork tests and experiments/spin_guide_cpu
branch: research-stable
commit: c33ce403b20e71c6776f03eab727efa4cd9f1f0a
pr: https://github.com/jjoshua2/verifier/pull/27
---

## Combined lattice verifier checks

The [reservation](../claims/X-verifier-fast-resume-integration.md) covers the four changes together.
The merged tree matches the projected 602 file hashes. The index launcher checks the bundled files
against the manifest. Report the full revision since the version label still says 2.9.1.
See [how to recover a stopped job](../VERIFICATION.md#lattice-checkpoints).

| Verifier PR | Tested head | Merge |
|---|---|---|
| [#19](https://github.com/jjoshua2/verifier/pull/19) | [`8fee664c`](https://github.com/jjoshua2/verifier/commit/8fee664c0c74f441f531d65c4a5b5f7b65006ba6) | [`fa888784`](https://github.com/jjoshua2/verifier/commit/fa888784b446314b58c2786fab2aff26af305878) |
| [#22](https://github.com/jjoshua2/verifier/pull/22) | [`46569e62`](https://github.com/jjoshua2/verifier/commit/46569e62aedf93f27d61f9889e8ab08510591fc2) | [`5de5dc04`](https://github.com/jjoshua2/verifier/commit/5de5dc049a4be4269044b962085e5e696400d68c) |
| [#26](https://github.com/jjoshua2/verifier/pull/26) | [`61712e61`](https://github.com/jjoshua2/verifier/commit/61712e615da070552bc03f5da64caf1673ac6dd8) | [`f85f590c`](https://github.com/jjoshua2/verifier/commit/f85f590c6320b5c6e888b91b17add8b1b4b366f4) |
| [#27](https://github.com/jjoshua2/verifier/pull/27) | [`72e20f55`](https://github.com/jjoshua2/verifier/commit/72e20f5503ad608e624eb5751b81bc895095b77a) | [`c33ce403`](https://github.com/jjoshua2/verifier/commit/c33ce403b20e71c6776f03eab727efa4cd9f1f0a) |

## Fixed-input comparison on square 196

The [benchmark](../audit/fast-resume/compare.json) used a shared x86-64 CPU, GCC 14.2,
FP64, one thread and seed 96341849. For the same [#634 inputs](../audit/spin-634-fast-resume/entry.sha256),
the [decision check](../audit/fast-resume/decisions.json) matched all 816,144 events.
The 4,096 mixed paths had the same endpoints, counters and 68 dense replays.
Numbers below compare the medians of batch CPU time. Timing variability across batches is material.

| Batches | Earlier | Integrated | Faster batches |
|---|---:|---:|---:|
| Mixed | 1.23340 s | 1.09908 s | 14/16 |
| Dense only | 0.69858 s | 0.61569 s | 4/4 |
| Direct only | 0.882 ms | 0.982 ms | 1/4 |

The direct-only path regressed by 0.10 ms on this small test. The measured mixed gain
cannot be applied to every block or to the whole pair. The [earlier four-sweep test](2026-12-29-X-spin-634-burn-kernel-Codex.md)
also included the C host.

The [full-width restart](../audit/fast-resume/replay.json) used seed 96341863 with four OpenMP
threads. Save at sweep 4, close the host, open a new one and reconstruct all 256 chains × 16 replicas.
The next sweep matched the unbroken run in every sampler leaf, both guide random streams, weights,
configuration and movement hashes and all counters. Both boundaries also matched the
[pre-optimization replay](../audit/guided-spin-resume/replay-defaults.json).
The checkpoint occupied 955,306 bytes and took 0.075 s to save and 46.23 s to restore on this busy
host including validation. At sweep 5 there were 287 dense replays and a maximum checked error of
9.87e−9. These five sweeps test reproducibility. They supply no production draws or convergence result.

## Integration and limitations

[Per-test results](../audit/fast-resume/checks.json) cover 200 passing original test cases.
One opt-in full Hubbard pair was skipped. 7 index launcher tests passed.
The tests include the complex MPS case with h5py installed, sampler and estimator checks, refusals,
and a subprocess interrupted after a hybrid production block. The [trace hashes](../audit/fast-resume/trace.json)
matched and both 64-sample controls retained the same failing verdict. The [prior lattice checks](../audit/guided-spin-resume/checks.json)
cover both Hubbard and t-J samplers on the PR 27 head. The only further runtime diff here is guide.cpp.

Two original time-limited fixtures did not finish their intended measurements on this CPU.

* The isolation fixture requested 180 s. It stopped after the first 256 sweeps in 272.25 s with
  no estimate. Its assertion expects a number. The previous stable pin reproduced the same failure after 340.00 s.
* In the CLI test, info, Néel, log-amplitude and exact diagonalization checks passed.
  The first score returned code 3 with `time_cap_in_burn_in`, zero samples and no estimate. The [first chunk](../audit/fast-resume/first_chunk.json)
  took 397.65 s for 256 of 4,096 sweeps against a 720 s score cap.

Both supplemental fixtures passed with only eight warm-up sweeps. The isolation check blocked the
forged score. The in-process control reported the injected −99. CLI seeds 5 and 6 each kept all
65,536 samples, reported `full_budget: false` and screen evidence, and could not verify a record
when combined. These were two first samplers.
The [supplemental harness](../audit/fast-resume/check_screens.py) copies the fixtures temporarily.
The research pair uses the full warm-up and sample budgets. No scorer assertion, gate, default
sample count or repository test was changed for these reruns.

## Reproduce

From the merged verifier checkout with the signed #634 directory in `ENTRY`, the audit
directory in `AUDIT`, and the pinned dependencies installed, use the following commands.
The JSON test report lists the pytest selections. Use one BLAS thread and JAX x64.

```sh
export PYTHONPATH="$PWD:$PYTHONPATH" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_ENABLE_X64=true
work=$(mktemp -d)
git show 0cc96966e85493fce7f28d19c43e365bd15eec0d:qrec_verify/guide.cpp > "$work/old-guide.cpp"
for test in compare decisions
do
  OMP_NUM_THREADS=1 python "experiments/spin_guide_cpu/$test.py" "$work/old-guide.cpp" "$ENTRY" experiments/spin_production/hot.npz
done
OMP_NUM_THREADS=4 python "$AUDIT/replay_634.py" "$ENTRY"
python "$AUDIT/check_screens.py" .
```

The [new pair](../claims/X-spin-634-fast-resume-pair.md) has its own reservation.
Preserve any terminal result. An interruption can only use the identical frozen command and private progress.
