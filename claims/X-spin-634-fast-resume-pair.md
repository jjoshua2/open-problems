---
item: X-spin-634-fast-resume-pair
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T20:44Z
branch: research-stable
index_commit: 4e58bb509dca9e9e0fd2c754aff8975fc6906056
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Fresh full CPU pair, optimized FP64 guide, hybrid PT v2, host reuse, compact second estimator, trace and resumable sampler checkpoints
prior: X-spin-634-hybrid-v2-pair, X-sq196-06-634-cpu-long-pair, X-sq196-06-634-hybrid-pair, X-verifier-fast-resume-integration
baseline: Signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, prior v2 attempt stopped before production
change: Use a new output directory, a tested combined verifier with checkpoints and predeclared seeds 3324911349 and 3577431295
gate: Two independent full 65536-sample cards, unchanged 4096 + 16 warm-up, exit zero and passed true. Inspect mixing, tails, uncertainty and agreement before any three-combined-SE gain claim.
budget: One CPU pair, 90 hours per sampler. Continue only interrupted progress under the identical pin and settings. No replacement seeds, splicing, reuse of old draws or retry after a verdict.
---

**Overlap check.** The earlier ordinary and v1 runs were stopped and released. Both logs that must remain open throughout the v2 run had no open handles. The original session is gone. X-spin-tail-stability covers a separate feasibility test. No changes to entry files or submissions.

**Progress.** 2026-12-29. Reserved. Launch contingent on the integrated release checks.

**Launch, 2026-12-29 at 21:30 UTC.** The old v2 logs again had no open handles and no later
result before dispatch. Started a separate sequential CPU pair from [index eff31931](https://github.com/jjoshua2/open-problems/commit/eff319314c09dfd26933f85784a6196519f7d7bf)
using [verifier c33ce403](https://github.com/jjoshua2/verifier/commit/c33ce403b20e71c6776f03eab727efa4cd9f1f0a).
The [integration report](../log/2026-12-29-X-verifier-fast-resume-integration-Codex.md) records the fixed-path,
recovery and timing checks. All 76 files in the frozen launcher and bundle matched the index.
The [input hashes](../audit/spin-634-fast-resume/entry.sha256) include the signed state, C host, guide, reference rows
and instance. See the [plan](../audit/spin-634-fast-resume/plan.json) and [command](../audit/spin-634-fast-resume/run.sh).
The run uses fresh seeds and no sampler data from prior attempts.

| Stage | Seed | Chains | Burn per chain | Retained target |
|---|---:|---|---:|---:|
| Hybrid PT v2 | 3324911349 | 256 × 16 replicas | 4,096 guided + 16 ordinary | 65,536 |
| Independent exchange | 3577431295 | 1,024 | 4,096 guided + 16 ordinary | 65,536 |

**Recovery on the original host.** The private job directory is
`/workspace/scratch/7af209fb67cb/round5/pair`, initial command session `70693`.
Inspect the original process and directory first. A stale session label alone is insufficient.
Preserve the plan, progress, diagnostics, traces, logs, files and the frozen `index` directory.
An existing terminal verdict, including a failed card, ends the attempt. If interrupted without a
verdict and the original processes have stopped, use the identical command in the original directory.

```sh
bash run.sh >>runner.log 2>&1
```

The [snapshot reader](../audit/spin-634-fast-resume/read_progress.py) checks a copy without locking, modifying
or restoring the live state. Keep private arrays on this host. The archived metadata cannot restore
the run if the workspace disappears. Record any `resumed_at` values, the timing, both gates and
the complete trace checks before interpreting a result.

**First checkpoint, 2026-12-29 at 21:41 UTC.** The [132 reference configurations](../audit/spin-634-fast-resume/logpsi.json)
passed with maximum absolute log-magnitude difference 4.89e−8 and zero phase difference. The
[first checkpoint](../audit/spin-634-fast-resume/first-save.json) at 4/4,112 sweeps had 978,582 bytes. The private
archive passed a checksum readback on a copy. Its provenance, seed, cap, thread settings, report
path and trace flag matched the frozen plan. The guide engine hash matches the [full-width replay](../audit/fast-resume/replay.json).
The [reported counts](../audit/spin-634-fast-resume/burn-progress.json) matched the saved guide counters,
including 216 dense replays, zero target repeat error and maximum checked error 9.91e−9.

**Timing risk.** The first four guided sweeps took 449.1 s on a busy shared host, or 511.3 s
including startup in the scorer clock. The [cold-start warning](../audit/spin-634-fast-resume/first.log)
projects 145.4 h of guided burn if that rate persists. This exceeds the 90 h first-sampler limit
before production. The first interval includes startup and the machine was under load.
Reassess using the interval from sweep 4 to 68 and later warm intervals. Even with no production
cost the remaining guided sweeps need to average below 79.1 s per sweep. Keep the limit fixed.
There were zero production blocks at this snapshot. The second sampler is pending. There is no
energy, mixing conclusion, record or measured full-pair speedup.

**Follow-up, 2026-12-29 at 22:24 UTC.** The original runner and scorer still held their logs
open. No verdict, new process or restart. See the [timing breakdown](../VERIFICATION.md#reading-the-634-timing-warning)
for the cold calculation and host contention. A corrected estimate still exceeds 90 h.
Continue the same frozen run. Do not adopt the separate draft mid-run.

**First warm checkpoint, December 29 at 22:40 UTC.** [Readback and counters](../audit/spin-634-fast-resume/warm-68.json)
from [the summary script](../audit/spin-634-fast-resume/warm_report.py) confirm the same plan, seed, trace,
engine, checksum and zero restarts. The original process advanced from sweep 4 to 68.
The 64 sweeps took 3,524.92 s or 55.08 s/sweep. If this rate persists, guided burn finishes
at 62.75 h of scorer time, leaving 27.25 h inside the first 90 h cap. This includes no allowance
for the 16 ordinary sweeps or first-sampler production. The second sampler has its own cap.

All 4,096 replica slots had moved at least 23 times, counting corrected and direct moves.
253 of 256 ladders had at least one accepted configuration change from the guide at physical
temperature. The median count was 30. The other three need further observation. Direct moves
and temperature exchanges are separate. All 68 reference paths completed, with 3,804 replays,
zero repeat discrepancy and maximum final error 9.995e−9. No production draws or mixing verdict.
Check at 132 and later saves for rates and zero counts. Do not shorten burn or override the movement gate.

**Resumed December 29 at 18:51 ET.** The first scorer and runner no longer held their logs open. There was no verdict.
The original sweep-68 checkpoint passed checksum and plan checks. Repeated the identical command in the same directory
(session 20330). The log confirmed 68 burn sweeps, zero blocks and 67.3 minutes carried forward. No change to
`c33ce403`, thread settings, seeds, budget or the private sampler state.

**December 29 at 19:06 ET.** [Readback at sweep 132](../audit/spin-634-fast-resume/warm-132.json) confirms the single
resume at sweep 68 and zero blocks. Every one of the 4,096 replica slots had at least 42 moves. All 256 ladders
changed configuration through the guide at physical temperature, with minimum 7 and median 64 changes.
All 132 reference paths completed, with 7,344 dense replays, zero repeat discrepancy and maximum final error
9.9985e−9. Movement alone cannot establish mixing or the uncertainty of an energy.

The next 64 sweeps took 899.39 seconds (14.05 s/sweep, or 14.19 including restart overhead).
At the latest rate the 4,096 guided sweeps would finish at 16.85 h on the first scorer clock, leaving
73.15 h for the 16 ordinary sweeps and production. The two warm times differ greatly on the same binary.
Recheck at sweep 196 and later. Exclude downtime from scorer time. No second sampler or energy yet.

**Interrupted December 30.** The original scratch checkout, plan on disk, process and private checkpoint
are gone. The latest confirmed save is 132. [Interruption record](../log/2026-12-30-X-spin-634-fast-resume-pair-Codex.md).
The old paths and session numbers above are historical. The summary cannot restore arrays.
See the [separate zero-start replay](X-spin-634-private-recovery.md).
