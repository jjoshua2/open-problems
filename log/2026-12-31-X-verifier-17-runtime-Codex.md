---
item: X-verifier-17-runtime
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: 073c76b9fe0a148e839ece0f186165c2d45dace1
system: HEG2D/square_37_P_37_0_40
method: Measure separate time budgets for the two ordinary samplers of frozen PR 17 at 50ee1029
prior: X-verifier-dec31-release-audit, E-209, E-488, X-pair24-17-approved-muse
baseline: Earlier research estimate −0.02445297 ± 0.00000029 Ha/e. Frozen checkpoint 21f4c287d6bdf9baf86444e39a98bd1eb57fba195dc0505646feafd689e7dd46
control: Instance, source, weights and verifier digest matched. Both timing windows finite. Split-run controls passed.
comparison: The first sampler qualified with a warning. The second timed out at 61,440 complete draws. No combined estimate.
retry: Closed after the single replacement attempt hit the second time gate. No further launch.
outcome: unresolved
evidence: diagnostic
evaluator: jjoshua2/verifier 50ee1029e4e97caefa72a4374622e18d5e417d93 and the identical scorer source digest on the split workflow
artifacts: audit/verifier-dec31-release/time_17.py, time_17.jsonl and audit/verifier-dec31-release/jobs/53085787124/164472304295/17
branch: audit/dec31-heg17-budget
commit: 43132af71effbc1088281e8a71705c8110becaf1
pr: none
---

## Frozen #17 on December 31

The [first attempt](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382636) used 128 chains, step thinning 37, automatic CPU workers (four), x64, chunk 64 and 2.65 hours per score. The first sampler took 249.3 seconds for 2,500 burn moves. At 8,877.5 seconds it had completed 12 of the 16 blocks. At 9,574.89 seconds the time gate stopped local energy. Extending that completed-block rate gives about 3.27 hours before closing checks. The [public failure](../audit/verifier-dec31-release/jobs/53057245032/164293382636/17/summary.json) stands. The state uses neural backflow and an eight-step v9 path. It lacks the keys required by [pair2d](https://github.com/jjoshua2/verifier/blob/50ee1029e4e97caefa72a4374622e18d5e417d93/qrec_verify/heg_kernels/pair2d.py). The ordinary evaluator was correct to decline that fast path.

| Attempt | Budget and settings | Evidence and decision |
|---|---|---|
| Original, 20310017 then 20320017 | 65,536 each | 49,152 complete and 3,840 partial energy rows. No estimate. Second skipped. |
| Local timing, synthetic seed 17, chunk 64 | Four workers, 256 synthetic rows planned | Process killed with status 137 before a usable timing. Memory pressure possible. No measured score. |
| Local timing, synthetic seed 17, chunk 8 | Four workers, 50 timed moves across 128 chains and 128 timed energy rows per method after compilation | Both paths finite. [Raw timings](../audit/verifier-dec31-release/time_17.jsonl). No measured score. |
| [One recovery](https://github.com/jjoshua2/verifier/actions/runs/53085787124), original two seeds in order | Fresh directory, same pins and full budgets, 5.25 hours per sampler, 354 minutes per job, chunk 8 | First job [164385700315](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164385700315) qualified with a warning. Second sampler timed out during local energy. |

## Timing control

Run from a clean 50ee1029 checkout with the digest-checked files in [flagged-inputs.json](https://github.com/jjoshua2/verifier/blob/50ee1029e4e97caefa72a4374622e18d5e417d93/flagged-inputs.json) under `original/`. The [probe](../audit/verifier-dec31-release/time_17.py) checks the parsed instance, state file, parameter file and verifier digest before using the isolated JAX export. Local AMD EPYC 9V74, four logical CPUs, Python 3.12.16, JAX 0.8.3, NumPy 2.5.3. The original hosted machine was an EPYC 9V45 on Python 3.13.18. Timing does not establish a speed ratio across machines.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
export JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu PYTHONPATH="$PWD"
timeout 900 taskset -c 0-3 python -u "$INDEX/audit/verifier-dec31-release/time_17.py" 8
```

| Sampler | Seconds / move | Seconds / energy row | Burn moves, minimum to illustrative 1.25× | Projected hours |
|---|---:|---:|---:|---:|
| All electrons, reverse-over-reverse | 0.09642 | 0.10176 | 2,000 to 2,500 | 2.41–2.43 |
| One electron, finite differences of ψ | 0.09953 | 0.07069 | 74,000 to 92,500 | 3.86–4.37 |

The projection adds 512 × 37 production moves and 65,536 energies per sampler. These scenarios exclude compilation, gates and overhead. Actual adaptive burn can exceed the range. Even the shorter scenario takes 6.27 hours together, beyond the original 335-minute step. Each fits separately with some margin.

## Recovery rule

[Workflow and runner](https://github.com/jjoshua2/verifier/commit/43132af71effbc1088281e8a71705c8110becaf1) keep scorer digest `c1117cc4556c0ef971a74cd15aa19d87a7aaa1cac1c232415f6e3dfaac3a8842`. The workflow pauses only after the first card passes all existing validation, including any advisory warnings. Only the public plan and first card cross the boundary. Both file hashes, the full plan including runtime, and the first card must pass again before sampling. Up to four sequential CPU comparisons can locate a matching host. Only a preflight CPU mismatch before any measurement permits checking another host. No sampling retry, private checkpoint handoff, refit or live pin change. Use the final scoring job’s CARD lines alone for the pair and verify that its first two files match the first job. Preserve any failed attempt and missing evidence. No comparison with the frozen row until both cards and the combination validate.

On the split tree, `QMBL_FULL_PAIR=1 QMBL_TEST_SPLIT=1 python -m pytest -q -s tests/test_pair.py tests/test_continuum_streaming.py` passed all 37 checks in 116.81 seconds. The Hubbard control transferred only the two public files to an empty directory and reproduced −0.851353293347719 ± 0.000121600302184 per site, 131,072 draws per sampler. The five handoff controls exercised a warning, changed seeds, runtime mismatch, a modified card and a failed first score. A separate simulated wrapper check rejected a changed plan file. The scorer files and frozen input manifest are byte-identical to 50ee1029. These are controls only.

Use [check_17.py](../audit/verifier-dec31-release/check_17.py) with the workflow checkout, frozen data root and first job log. The planned pause has no summary. After a second scoring job returns, decode its log separately with the pinned reader and pass its decoded `17` directory to the first check with `--pair`. Both transferred files must match byte for byte. Add the actual second scoring job ID to [workflow_jobs.csv](../audit/verifier-dec31-release/workflow_jobs.csv) as `53085787124,<job>,17,,recovery-second` before running summarize.py. Keep CPU skips out of the score table.

## January 1 handoff, 4:47 a.m. Eastern

[Job 164385700315](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164385700315) finished seed 20310017 in 15,663.06 s after 2,500 burn moves and 65,536 draws across 128 chains. The first card qualified with a split R-hat warning on log amplitude (1.01394, energy 1.00457). The kinetic comparisons raised no alerts. The planned pause produced no summary. No pair estimate or comparison to the frozen row yet.

Using the first job's CARD lines, check_17.py at workflow checkout 43132af7 with upstream data 8f93cdc5 validated the plan, scorer, instance, first seed and qualification. [Artifact 18391301002](https://github.com/jjoshua2/verifier/actions/runs/53085787124/artifacts/18391301002) matched the Actions ZIP SHA-256 2961abc9e9990aa93d00415ec3a1ac3ca6b0a369ad059a6090e14e945a1e4170. Its [plan](../audit/verifier-dec31-release/handoff-17/plan.json) and [first card](../audit/verifier-dec31-release/handoff-17/first.json) matched the [decoded hashes](../audit/verifier-dec31-release/handoff-17/files.sha256). Keep this handoff separate from the ledger.

| Host | Job | Outcome |
|---|---|---|
| 1 | [164472096207](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164472096207) | CPU mismatch, scoring skipped |
| 2 | [164472171061](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164472171061) | CPU mismatch, scoring skipped |
| 3 | [164472250280](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164472250280) | CPU mismatch, scoring skipped |
| 4 | [164472304295](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164472304295) | CPU matched, handoff downloaded, second scoring step running |

The three preflights supplied no scores. Host four was the only second scoring job.

## Final outcome

**January 1, 8:47 a.m. Eastern. Closed unresolved.** The [fourth host](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164472304295) reached 18,901.26 seconds against a 5.25-hour cap. [Seed 20320017](../audit/verifier-dec31-release/jobs/53085787124/164472304295/17/second.json) used ordinary one-electron moves, 128 chains, thinning 37, four workers and chunk size eight. Burn took 8,800.6 s for 74,000 moves. The local timing projection underestimated the hosted cost. The last complete block ended at 18,316.8 s. Of 16 blocks of 4,096 draws, 15 completed. The [scorer](https://github.com/jjoshua2/verifier/blob/43132af71effbc1088281e8a71705c8110becaf1/qrec_verify/continuum.py#L1118-L1129) returned before committing the final block. Its 3,680 local-energy rows do not increase the count of 61,440 complete draws.

The [summary](../audit/verifier-dec31-release/jobs/53085787124/164472304295/17/summary.json) records the failed time check, incomplete second score and missing closing diagnostics. The first card retains its split R-hat warning. No combined estimate, entry, comparison to the earlier estimate or physics rejection. Both attempts remain in [results.csv](../audit/verifier-dec31-release/results.csv). No new run.

Decoded only job 164472304295 with read_receipts.py. The downloaded handoff ZIP digest matched the first upload. Running check_17.py with the first log and `--pair` against the decoded final directory matched both public files byte for byte. The [job mapping](../audit/verifier-dec31-release/workflow_jobs.csv) now names that job as recovery-second. Offline recombination at 43132af7 against upstream 8f93cdc5 reproduced the failure and summarize.py retained the recovery as one attempt.
