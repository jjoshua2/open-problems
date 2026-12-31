---
item: X-spin-634-private-recovery
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T18:50Z
branch: research-stable
index_commit: d729eab0df55be6d674bdb8a65ef50e6db536239
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Recover lost CPU pair as a separate zero-start replay on a new pinned release with private checkpoint storage
prior: X-spin-634-fast-resume-pair, X-spin-634-lazy-guide, X-spin-634-hybrid-mixing, X-verifier-six-pr-integration
baseline: Signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b, original attempt last confirmed at sweep 132, no recoverable private arrays
change: New directory outside the session scratch checkout with the delayed determinant guide. Use the original precommitted seeds 3324911349 and 3577431295, no old draws
gate: Require reference match, two full passing 65536-sample cards, 4096 guided plus 16 ordinary burn sweeps, check both traces, mixing and tails before any three-combined-SE gain claim
budget: One sequential CPU pair, 90 h per sampler. Only proceed if no earlier result or active run exists. Stop at any verdict. No reroll or combining attempts.
---

The missing pair has its own interruption report. This is a verification of the same submitted state. Other claims on the cell cover separate state development or diagnostics. No submission changes.

**Launch December 30 at 18:52 UTC.** The [earlier attempt](../log/2026-12-30-X-spin-634-fast-resume-pair-Codex.md)
had no local process, score or remaining checkpoint. This fresh replay uses [verifier 248067cf](https://github.com/jjoshua2/verifier/commit/248067cfa4da20afa2d92c50c1670c1254aa2b9b)
from [index 46b4343b](https://github.com/jjoshua2/open-problems/commit/46b4343b0c9d86566761e0e1b84eaae6212677fb).
The launcher, revision, manifest and all bundled files matched the published blobs.
[Plan](../audit/spin-634-private-recovery/plan.json) · [Command](../audit/spin-634-private-recovery/run.sh) · [Input hashes](../audit/spin-634-private-recovery/entry.sha256).

The signed [source files](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/entry)
were checked against Git. The instance, state and guide, reference file and generated square.dat match the previous
SHA-256 values. The native binary rebuilt on this machine has a different hash. [Direct comparison](../audit/spin-634-private-recovery/preflight.log)
passed on 132 reference rows and three near-node rows in both orders.
[Isolated logpsi check](../audit/spin-634-private-recovery/logpsi.log) passed with max log error 4.89e−8 and zero phase error.
The [first save](../audit/spin-634-private-recovery/first-4.json) matched its plan and checksum. Every recorded guide
counter at step 4 matched the old attempt. Six OpenMP threads, one BLAS thread, normal priority.
The machine and CPU availability have changed. Do not attribute wall-time differences to the guide patch alone.

**Recovery.** The private job, inputs, dependencies and frozen runtime are kept together on the original
machine at `/workspace/shared/qmbl-private/634-dec30` outside the temporary checkout. Initial session 78690.
Check the original process, `runner.log`, scorer logs, locks, verdict and actual progress first.
A missing session identifier alone does not imply a dead run. From that directory inspect a snapshot using
`OPENBLAS_NUM_THREADS=1 deps/bin/python read_progress.py first` or `second`. Only after a confirmed stop
without a verdict on the same machine, resume with `bash run.sh >>runner.log 2>&1`. The private archive
is the only restart state. There is no guarantee of persistence across machine loss.
Keep the original plan and every warning. Do not mix the two attempts.

**At sweep 68** the [checkpoint summary](../audit/spin-634-private-recovery/warm-68.json) passed its checksum and plan checks.
All recorded guide counters and both movement summaries match the [previous save](../audit/spin-634-fast-resume/warm-68.json)
at the same seed, down to the reported numerical errors. The 4,096 replicas all moved at least 23 times.
At physical temperature 253 of 256 ladders changed, 7,461 changes total. This comparison uses aggregate data.
It cannot establish identical private arrays, independent replication, mixing or a score.

Sweeps 5–68 took 423.58 s, or 6.62 s per sweep. If that rate held, the guide would finish
in 7.53 h from launch. This projection excludes 16 ordinary sweeps, production, checks, and the second sampler.
No production blocks and no resumes. See [timing history](../VERIFICATION.md#reading-the-634-timing-warning).

**Same-seed comparison at 132.** The [new summary](../audit/spin-634-private-recovery/warm-132.json)
matches every recorded guide counter and both movement summaries of the [old save](../audit/spin-634-fast-resume/warm-132.json)
across 105,971,712 inner attempts. All 256 ladders changed at physical temperature at least seven times.
The original private arrays did not survive, so a full trajectory comparison is unavailable.

**Latest recorded checkpoint.** At [sweep 1348](../audit/spin-634-private-recovery/warm-1348.json) the checksum
and plan matched. 182,005 physical changes, minimum 602, median 708.5, maximum 809.
75,051 full replays. Target repeat discrepancy 0.
No resumes, production blocks, mixing verdict or energy at that save.

| End sweep | Seconds in last 64 | Seconds per sweep | Guide hours at that interval |
|---:|---:|---:|---:|
| [68](../audit/spin-634-private-recovery/warm-68.json) | 423.58 | 6.62 | 7.53 |
| [132](../audit/spin-634-private-recovery/warm-132.json) | 197.28 | 3.08 | 3.57 |
| [196](../audit/spin-634-private-recovery/warm-196.json) | 266.42 | 4.16 | 4.76 |
| [260](../audit/spin-634-private-recovery/warm-260.json) | 467.83 | 7.31 | 8.17 |
| [324](../audit/spin-634-private-recovery/warm-324.json) | 225.96 | 3.53 | 4.14 |
| [388](../audit/spin-634-private-recovery/warm-388.json) | 234.42 | 3.66 | 4.28 |
| [452](../audit/spin-634-private-recovery/warm-452.json) | 173.01 | 2.70 | 3.29 |
| [516](../audit/spin-634-private-recovery/warm-516.json) | 150.05 | 2.34 | 2.93 |
| [580](../audit/spin-634-private-recovery/warm-580.json) | 159.02 | 2.48 | 3.07 |
| [644](../audit/spin-634-private-recovery/warm-644.json) | 161.24 | 2.52 | 3.10 |
| [708](../audit/spin-634-private-recovery/warm-708.json) | 156.65 | 2.45 | 3.03 |
| [772](../audit/spin-634-private-recovery/warm-772.json) | 159.82 | 2.50 | 3.08 |
| [836](../audit/spin-634-private-recovery/warm-836.json) | 309.54 | 4.84 | 5.24 |
| [900](../audit/spin-634-private-recovery/warm-900.json) | 305.36 | 4.77 | 5.18 |
| [964](../audit/spin-634-private-recovery/warm-964.json) | 325.44 | 5.08 | 5.46 |
| [1028](../audit/spin-634-private-recovery/warm-1028.json) | 322.97 | 5.05 | 5.43 |
| [1092](../audit/spin-634-private-recovery/warm-1092.json) | 335.74 | 5.25 | 5.60 |
| [1156](../audit/spin-634-private-recovery/warm-1156.json) | 324.72 | 5.07 | 5.45 |
| [1220](../audit/spin-634-private-recovery/warm-1220.json) | 313.06 | 4.89 | 5.30 |
| [1284](../audit/spin-634-private-recovery/warm-1284.json) | 323.23 | 5.05 | 5.43 |
| [1348](../audit/spin-634-private-recovery/warm-1348.json) | 329.49 | 5.15 | 5.51 |

Average of all warm intervals through 1348, 4.21 s per sweep. Projecting only the remaining
2,748 guide sweeps at that average and counting elapsed scorer time once gives 4.80 h total.
The scorer's built-in forecast uses the fastest of the last three intervals to check the budget.
Neither estimate covers ordinary warm-up, production, final checks or the second score.
The [panel experiment](https://github.com/jjoshua2/verifier/pull/34) uses archived inputs and does not affect this run.

**December 31, unresolved.** The last recoverable summary confirms 1,348 guide sweeps and zero blocks.
The private checkpoint and original machine are unavailable here. [Interruption report](../log/2026-12-31-X-spin-634-private-recovery-Codex.md).
There is no new score. Do not reconstruct progress from a JSON summary or launch a duplicate.
