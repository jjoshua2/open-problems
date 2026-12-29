---
item: X-spin-634-hybrid-v2-pair
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: unknown
date: 2026-12-29
index_commit: 369e5b918fed46f40d27137d4936aef2fc5824d1
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Full CPU research pair, corrected PT v2 with four physical refreshes, C host deduplication if validated, compact independent second estimator
prior: X-spin-634-physical-refresh, X-spin-634-hybrid-mixing, X-sq196-06-634-guided-burn-timing, E-496
baseline: Frozen state at f6b0b5d8, square.dat SHA256 039394b162d6515b12487bc8bcfcd92bc95d54c2b9f26a741a13e30dc61f34a0, stable fff2a682
control: Passed the 132 C reference rows before warm-up. No complete sampler or pair.
comparison: No production blocks in the available report. Energy, error bar and the three-SE comparison remain unavailable.
retry: Recover the original session and inspect its files first. If lost, record the interruption and reserve a separate attempt on a durable host with checkpoint support.
outcome: unresolved
evidence: none
evaluator: Research 2.9.1 at jjoshua2/verifier 0cc96966e85493fce7f28d19c43e365bd15eec0d
artifacts: audit/spin-634-v2/plan.json, logpsi.json, first.log and burn-progress.json
branch: research-stable
commit: 0cc96966e85493fce7f28d19c43e365bd15eec0d
pr: https://github.com/jjoshua2/verifier/pull/18
---

## Square 196 v2 attempt remains unresolved

The [reservation and command](../claims/X-spin-634-hybrid-v2-pair.md) fixed one sequential pair with
90 h per sampler on the signed state from f6b0b5d8. The launch used [index f3976efa](https://github.com/jjoshua2/open-problems/commit/f3976efab534da6470db86e9de407e7320c9b028)
and the [frozen plan](../audit/spin-634-v2/plan.json). It ran on a shared Xeon CPU with
six OpenMP threads, one BLAS thread and JAX x64. The [132 reference rows](../audit/spin-634-v2/logpsi.json)
passed with a largest absolute log-magnitude difference of 4.89e−8 and zero phase difference.

| Sampler | Planned | Last available evidence |
|---|---|---|
| Hybrid PT v2, seed 96341831 | 256 chains × 16 replicas, 4,096 guided + 16 ordinary sweeps, 65,536 retained samples | [Sweep 4](../audit/spin-634-v2/first.log), after 215.3 s. The [report](../audit/spin-634-v2/burn-progress.json) records 250 dense replays and a maximum checked error of 9.99e−9. No production blocks in the snapshot. |
| Independent exchange, seed 96341857 | 1,024 chains, same burn and retained count | No start or output visible. |

On December 29 the workspace lost access to the command session. The last available
file still shows the first burn chunk. There is no exit status, scorecard or summary.
The missing session does not establish whether the process exited. Check for a later
original result before any new dispatch. A stale `running` label alone cannot establish liveness.

The [ordinary run](2026-12-29-X-sq196-06-634-cpu-long-pair-Hubbard.md) and
[earlier hybrid](2026-12-29-X-sq196-06-634-hybrid-pair-Hubbard.md) were stopped separately.
No pair result, energy gain, mixing conclusion or submission follows from these attempts.
The diagnostics on 2.9.1 lack sampler state. Keep the original directory and seeds frozen.

**Follow-up on December 29 at 20:43 UTC.** The original session was unavailable. The [lease probe](../audit/fast-resume/check_runner.py) found no process holding either runner.log or results/first.log, while it detected a concurrent control writer. The [runner](https://github.com/jjoshua2/verifier/blob/0cc96966e85493fce7f28d19c43e365bd15eec0d/run_pair.py) keeps the stage log open while the child runs. No later files or exit status appeared. This establishes that the attempt ended, with no known cause and no usable result. See the [new reservation](../claims/X-spin-634-fast-resume-pair.md).
